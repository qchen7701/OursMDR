#ifndef _MDR_REORDERED_FILE_RETRIEVER_HPP
#define _MDR_REORDERED_FILE_RETRIEVER_HPP

#include "RetrieverInterface.hpp"
#include "RefactorUtils.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace MDR {
    class ReorderedFileRetriever : public concepts::RetrieverInterface {
    public:
        ReorderedFileRetriever(const std::string& metadata_file, const std::string& data_file)
            : metadata_file(metadata_file), data_files{data_file} {}

        ReorderedFileRetriever(const std::string& metadata_file, const std::vector<std::string>& data_files)
            : metadata_file(metadata_file), data_files(data_files) {}

        std::vector<std::vector<const uint8_t*>> retrieve_level_components(const std::vector<std::vector<uint32_t>>& level_sizes, const std::vector<uint32_t>& retrieve_sizes, const std::vector<uint8_t>& prev_level_num_bitplanes, const std::vector<uint8_t>& level_num_bitplanes){
            (void) retrieve_sizes;
            release();
            initialize_layout(level_sizes);

            const uint32_t prev_component_count = count_components(prev_level_num_bitplanes);
            const uint32_t component_count = count_components(level_num_bitplanes);
            const uint32_t prev_bytes = reorganized_prefix_bytes[prev_component_count];
            const uint32_t bytes = reorganized_prefix_bytes[component_count];
            const uint32_t retrieve_size = bytes - prev_bytes;

            uint8_t * buffer = (uint8_t *) malloc(retrieve_size);
            read_reorganized_range(prev_bytes, retrieve_size, buffer);
            reorganized_buffer = buffer;

            std::vector<std::vector<const uint8_t*>> level_components(level_sizes.size());
            std::vector<uint8_t> level_component_index(level_sizes.size(), 0);
            for(int i=0; i<prev_component_count; i++){
                level_component_index[reorganized_order[i]] ++;
            }

            const uint8_t * pos = reorganized_buffer;
            for(int i=prev_component_count; i<component_count; i++){
                const uint8_t level = reorganized_order[i];
                const uint8_t bitplane = level_component_index[level]++;
                level_components[level].push_back(pos);
                pos += level_sizes[level][bitplane];
            }
            return level_components;
        }

        uint8_t * load_metadata() const {
            FILE * file = fopen(metadata_file.c_str(), "rb");
            fseek(file, 0, SEEK_END);
            uint32_t num_bytes = ftell(file);
            rewind(file);
            uint8_t * metadata = (uint8_t *) malloc(num_bytes);
            const size_t read_count = fread(metadata, 1, num_bytes, file);
            (void) read_count;
            fclose(file);
            return metadata;
        }

        void release(){
            if(reorganized_buffer){
                free(reorganized_buffer);
                reorganized_buffer = NULL;
            }
        }

        void print() const {
            std::cout << "Reordered file retriever." << std::endl;
        }

    private:
        uint64_t get_file_size(const std::string& file_name) const {
            FILE * file = fopen(file_name.c_str(), "rb");
            if(file == NULL){
                std::cerr << "Cannot open reordered input file " << file_name << std::endl;
                exit(-1);
            }
            fseek(file, 0, SEEK_END);
            const uint64_t num_bytes = ftell(file);
            fclose(file);
            return num_bytes;
        }

        void initialize_file_offsets(){
            if(file_offsets_initialized) return;
            file_prefix_bytes.clear();
            file_prefix_bytes.push_back(0);
            for(const auto& file_name : data_files){
                file_prefix_bytes.push_back(file_prefix_bytes.back() + get_file_size(file_name));
            }
            file_offsets_initialized = true;
        }

        void read_reorganized_range(uint64_t begin, uint64_t size, uint8_t * buffer){
            initialize_file_offsets();
            if(size == 0) return;
            if(data_files.empty()){
                std::cerr << "No reordered input file is provided." << std::endl;
                exit(-1);
            }
            if(begin + size > file_prefix_bytes.back()){
                std::cerr << "Requested reordered range exceeds provided input files." << std::endl;
                exit(-1);
            }

            uint64_t remaining = size;
            uint64_t current_offset = begin;
            uint8_t * buffer_pos = buffer;
            std::vector<uint64_t> per_file_read_bytes(data_files.size(), 0);
            for(size_t i = 0; i < data_files.size() && remaining > 0; i++){
                if(current_offset >= file_prefix_bytes[i + 1]) continue;

                const uint64_t local_offset = std::max<uint64_t>(current_offset, file_prefix_bytes[i]) - file_prefix_bytes[i];
                const uint64_t available = file_prefix_bytes[i + 1] - file_prefix_bytes[i] - local_offset;
                const uint64_t read_size = std::min<uint64_t>(remaining, available);

                FILE * file = fopen(data_files[i].c_str(), "rb");
                if(file == NULL){
                    std::cerr << "Cannot open reordered input file " << data_files[i] << std::endl;
                    exit(-1);
                }
                if(fseek(file, local_offset, SEEK_SET)){
                    std::cerr << "Errors in fseek while retrieving from reordered file " << data_files[i] << std::endl;
                    fclose(file);
                    exit(-1);
                }
                const size_t read_count = fread(buffer_pos, 1, read_size, file);
                fclose(file);
                if(read_count != read_size){
                    std::cerr << "Errors in fread while retrieving from reordered file " << data_files[i] << std::endl;
                    exit(-1);
                }

                buffer_pos += read_size;
                current_offset += read_size;
                remaining -= read_size;
                per_file_read_bytes[i] += read_size;
            }

            if(remaining != 0){
                std::cerr << "Failed to read all requested reordered bytes." << std::endl;
                exit(-1);
            }

            std::cout << "Per-file retrieved bytes:" << std::endl;
            for(size_t i = 0; i < data_files.size(); i++){
                std::cout << "  [" << i << "] " << data_files[i] << ": " << per_file_read_bytes[i] << " bytes" << std::endl;
            }
        }

        void initialize_layout(const std::vector<std::vector<uint32_t>>& level_sizes){
            if(layout_initialized) return;
            uint32_t total_components = 0;
            for(const auto& level_size : level_sizes){
                total_components += level_size.size();
            }
            uint8_t * metadata = load_metadata();
            const uint8_t * metadata_pos = metadata;
            const uint8_t num_dims = *(metadata_pos ++);
            std::vector<uint32_t> dimensions;
            deserialize(metadata_pos, num_dims, dimensions);
            const uint8_t num_levels = *(metadata_pos ++);
            std::vector<float> level_error_bounds;
            std::vector<std::vector<double>> level_squared_errors;
            std::vector<std::vector<uint32_t>> metadata_level_sizes;
            std::vector<uint8_t> stopping_indices;
            std::vector<uint32_t> level_num;
            deserialize(metadata_pos, num_levels, level_error_bounds);
            deserialize(metadata_pos, num_levels, level_squared_errors);
            deserialize(metadata_pos, num_levels, metadata_level_sizes);
            deserialize(metadata_pos, num_levels, stopping_indices);
            deserialize(metadata_pos, num_levels, level_num);
            deserialize(metadata_pos, total_components, reorganized_order);
            deserialize(metadata_pos, total_components + 1, reorganized_prefix_errors);
            deserialize(metadata_pos, total_components + 1, reorganized_prefix_bytes);
            free(metadata);
            layout_initialized = true;
        }

        uint32_t count_components(const std::vector<uint8_t>& level_num_bitplanes) const {
            uint32_t total = 0;
            for(const auto count : level_num_bitplanes){
                total += count;
            }
            return total;
        }

        std::string metadata_file;
        std::vector<std::string> data_files;
        bool layout_initialized = false;
        bool file_offsets_initialized = false;
        uint8_t * reorganized_buffer = NULL;
        std::vector<uint64_t> file_prefix_bytes;
        std::vector<uint8_t> reorganized_order;
        std::vector<double> reorganized_prefix_errors;
        std::vector<uint32_t> reorganized_prefix_bytes;
    };
}

#endif
