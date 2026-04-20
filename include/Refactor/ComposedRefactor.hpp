#ifndef _MDR_COMPOSED_REFACTOR_HPP
#define _MDR_COMPOSED_REFACTOR_HPP

#include "RefactorInterface.hpp"
#include "Decomposer/Decomposer.hpp"
#include "Interleaver/Interleaver.hpp"
#include "BitplaneEncoder/BitplaneEncoder.hpp"
#include "ErrorCollector/ErrorCollector.hpp"
#include "ErrorEstimator/ErrorEstimator.hpp"
#include "LosslessCompressor/LevelCompressor.hpp"
#include "Writer/Writer.hpp"
#include "RefactorUtils.hpp"
#include <queue>

namespace MDR {
    // a decomposition-based scientific data refactor: compose a refactor using decomposer, interleaver, encoder, and error collector
    template<class T, class Decomposer, class Interleaver, class Encoder, class Compressor, class ErrorCollector, class Writer>
    class ComposedRefactor : public concepts::RefactorInterface<T> {
    public:
        ComposedRefactor(Decomposer decomposer, Interleaver interleaver, Encoder encoder, Compressor compressor, ErrorCollector collector, Writer writer)
            : decomposer(decomposer), interleaver(interleaver), encoder(encoder), compressor(compressor), collector(collector), writer(writer) {}

        void refactor(T const * data_, const std::vector<uint32_t>& dims, uint8_t target_level, uint8_t num_bitplanes){
            Timer timer;
            timer.start();
            dimensions = dims;
            uint32_t num_elements = 1;
            for(const auto& dim:dimensions){
                num_elements *= dim;
            }
            data = std::vector<T>(data_, data_ + num_elements);
            // if refactor successfully
            bool success = refactor(target_level, num_bitplanes);
            if(success){
                timer.end();
                timer.print("Refactor");
                timer.start();
                write_reorganized_components();
                timer.end();
                timer.print("Reorganize");
                timer.start();
                level_num = writer.write_level_components(reorganized_components, reorganized_sizes);
            }
            if(success){
                write_metadata();
                timer.end();
                timer.print("Disk write");
            }
            for(int i=0; i<level_components.size(); i++){
                for(int j=0; j<level_components[i].size(); j++){
                    free(level_components[i][j]);                    
                }
            }
            for(int i=0; i<reorganized_components.size(); i++){
                for(int j=0; j<reorganized_components[i].size(); j++){
                    free(reorganized_components[i][j]);
                }
            }
        }

        void write_metadata() const {
            uint32_t metadata_size = sizeof(uint8_t) + get_size(dimensions) // dimensions
                            + sizeof(uint8_t) + get_size(level_error_bounds) + get_size(level_squared_errors) + get_size(level_sizes) // level information
                            + get_size(stopping_indices) + get_size(level_num) + get_size(reorganized_order)
                            + get_size(reorganized_prefix_errors) + get_size(reorganized_prefix_bytes);
            uint8_t * metadata = (uint8_t *) malloc(metadata_size);
            uint8_t * metadata_pos = metadata;
            *(metadata_pos ++) = (uint8_t) dimensions.size();
            serialize(dimensions, metadata_pos);
            *(metadata_pos ++) = (uint8_t) level_error_bounds.size();
            serialize(level_error_bounds, metadata_pos);
            serialize(level_squared_errors, metadata_pos);
            serialize(level_sizes, metadata_pos);
            serialize(stopping_indices, metadata_pos);
            serialize(level_num, metadata_pos);
            serialize(reorganized_order, metadata_pos);
            serialize(reorganized_prefix_errors, metadata_pos);
            serialize(reorganized_prefix_bytes, metadata_pos);
            writer.write_metadata(metadata, metadata_size);
            free(metadata);
        }

        ~ComposedRefactor(){}

        void print() const {
            std::cout << "Composed refactor with the following components." << std::endl;
            std::cout << "Decomposer: "; decomposer.print();
            std::cout << "Interleaver: "; interleaver.print();
            std::cout << "Encoder: "; encoder.print();
        }
    private:
        struct UnitErrorGain {
            double unit_error_gain;
            uint8_t level;
            UnitErrorGain(double gain, uint8_t level) : unit_error_gain(gain), level(level) {}
        };

        struct CompareUnitErrorGain {
            bool operator()(const UnitErrorGain& lhs, const UnitErrorGain& rhs) const {
                return lhs.unit_error_gain < rhs.unit_error_gain;
            }
        };

        bool refactor(uint8_t target_level, uint8_t num_bitplanes){
            uint8_t max_level = log2(*min_element(dimensions.begin(), dimensions.end())) - 1;
            if(target_level > max_level){
                std::cerr << "Target level is higher than " << max_level << std::endl;
                return false;
            }
            // Timer timer;
            // decompose data hierarchically
            // timer.start();
            decomposer.decompose(data.data(), dimensions, target_level);
            // timer.end();
            // timer.print("Decompose");

            // encode level by level
            level_error_bounds.clear();
            level_squared_errors.clear();
            level_components.clear();
            level_sizes.clear();
            stopping_indices.clear();
            reorganized_order.clear();
            reorganized_prefix_errors.clear();
            reorganized_prefix_bytes.clear();
            reorganized_components.clear();
            reorganized_sizes.clear();
            auto level_dims = compute_level_dims(dimensions, target_level);
            auto level_elements = compute_level_elements(level_dims, target_level);
            std::vector<uint32_t> dims_dummy(dimensions.size(), 0);
            for(int i=0; i<=target_level; i++){
                // timer.start();
                const std::vector<uint32_t>& prev_dims = (i == 0) ? dims_dummy : level_dims[i - 1];
                T * buffer = (T *) malloc(level_elements[i] * sizeof(T));
                // extract level i component
                interleaver.interleave(data.data(), dimensions, level_dims[i], prev_dims, reinterpret_cast<T*>(buffer));
                // compute max coefficient as level error bound
                T level_max_error = compute_max_abs_value(reinterpret_cast<T*>(buffer), level_elements[i]);
                level_error_bounds.push_back(level_max_error);
                // timer.end();
                // timer.print("Interleave");
                // collect errors
                // auto collected_error = s_collector.collect_level_error(buffer, level_elements[i], num_bitplanes, level_max_error);
                // level_squared_errors.push_back(collected_error);
                // encode level data
                // timer.start();
                int level_exp = 0;
                frexp(level_max_error, &level_exp);
                std::vector<uint32_t> stream_sizes;
                std::vector<double> level_sq_err;
                auto streams = encoder.encode(buffer, level_elements[i], level_exp, num_bitplanes, stream_sizes, level_sq_err);
                free(buffer);
                level_squared_errors.push_back(level_sq_err);
                // timer.end();
                // timer.print("Encoding");
                // timer.start();
                // lossless compression
                uint8_t stopping_index = compressor.compress_level(streams, stream_sizes);
                stopping_indices.push_back(stopping_index);
                // record encoded level data and size
                level_components.push_back(streams);
                level_sizes.push_back(stream_sizes);
                // timer.end();
                // timer.print("Lossless time");
            }
            generate_reorganization_metadata();
            // print_vec("level sizes", level_sizes);
            return true;
        }

        void generate_reorganization_metadata(){
            MaxErrorEstimatorOB<T> estimator(dimensions.size());
            MaxErrorCollector<T> collector;
            std::vector<std::vector<double>> level_abs_errors;
            level_abs_errors.reserve(level_squared_errors.size());
            for(int i=0; i<level_squared_errors.size(); i++){
                level_abs_errors.push_back(collector.collect_level_error(NULL, 0, level_squared_errors[i].size(), level_error_bounds[i]));
            }

            std::vector<uint8_t> index(level_sizes.size(), 0);
            double accumulated_error = 0;
            for(int i=0; i<level_sizes.size(); i++){
                accumulated_error += estimator.estimate_error(level_abs_errors[i][0], i);
            }
            reorganized_prefix_errors.push_back(accumulated_error);
            reorganized_prefix_bytes.push_back(0);

            std::priority_queue<UnitErrorGain, std::vector<UnitErrorGain>, CompareUnitErrorGain> heap;
            for(int i=0; i<level_sizes.size(); i++){
                append_reorganized_component(i, index[i], level_abs_errors, estimator, accumulated_error);
                index[i] ++;
                if(index[i] < level_sizes[i].size()){
                    double error_gain = estimator.estimate_error_gain(accumulated_error, level_abs_errors[i][index[i]], level_abs_errors[i][index[i] + 1], i);
                    heap.push(UnitErrorGain(error_gain / level_sizes[i][index[i]], i));
                }
            }

            while(!heap.empty()){
                auto unit_error_gain = heap.top();
                heap.pop();
                const int level = unit_error_gain.level;
                const int bitplane = index[level];
                append_reorganized_component(level, bitplane, level_abs_errors, estimator, accumulated_error);
                index[level] ++;
                if(index[level] < level_sizes[level].size()){
                    double error_gain = estimator.estimate_error_gain(accumulated_error, level_abs_errors[level][index[level]], level_abs_errors[level][index[level] + 1], level);
                    heap.push(UnitErrorGain(error_gain / level_sizes[level][index[level]], level));
                }
            }
        }

        void append_reorganized_component(int level, int bitplane, const std::vector<std::vector<double>>& level_abs_errors, const MaxErrorEstimatorOB<T>& estimator, double& accumulated_error){
            reorganized_order.push_back(level);
            reorganized_prefix_bytes.push_back(reorganized_prefix_bytes.back() + level_sizes[level][bitplane]);
            accumulated_error -= estimator.estimate_error(level_abs_errors[level][bitplane], level);
            accumulated_error += estimator.estimate_error(level_abs_errors[level][bitplane + 1], level);
            reorganized_prefix_errors.push_back(accumulated_error);
        }

        void write_reorganized_components(){
            const uint32_t total_size = reorganized_prefix_bytes.empty() ? 0 : reorganized_prefix_bytes.back();
            uint8_t * buffer = (uint8_t *) malloc(total_size);
            uint8_t * buffer_pos = buffer;
            std::vector<uint8_t> level_component_index(level_sizes.size(), 0);
            for(const auto level : reorganized_order){
                const uint8_t bitplane = level_component_index[level]++;
                memcpy(buffer_pos, level_components[level][bitplane], level_sizes[level][bitplane]);
                buffer_pos += level_sizes[level][bitplane];
            }
            reorganized_components = std::vector<std::vector<uint8_t*>>(1);
            reorganized_components[0].push_back(buffer);
            reorganized_sizes = std::vector<std::vector<uint32_t>>(1);
            reorganized_sizes[0].push_back(total_size);
        }

        Decomposer decomposer;
        Interleaver interleaver;
        Encoder encoder;
        Compressor compressor;
        ErrorCollector collector;
        Writer writer;
        std::vector<T> data;
        std::vector<uint32_t> dimensions;
        std::vector<T> level_error_bounds;
        std::vector<uint8_t> stopping_indices;
        std::vector<std::vector<uint8_t*>> level_components;
        std::vector<std::vector<uint32_t>> level_sizes;
        std::vector<uint32_t> level_num;
        std::vector<std::vector<double>> level_squared_errors;
        std::vector<uint8_t> reorganized_order;
        std::vector<double> reorganized_prefix_errors;
        std::vector<uint32_t> reorganized_prefix_bytes;
        std::vector<std::vector<uint8_t*>> reorganized_components;
        std::vector<std::vector<uint32_t>> reorganized_sizes;
    };
}
#endif
