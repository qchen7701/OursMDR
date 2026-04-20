#ifndef _MDR_REORDERED_FILE_WRITER_HPP
#define _MDR_REORDERED_FILE_WRITER_HPP

#include "WriterInterface.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace MDR {
    class ReorderedFileWriter : public concepts::WriterInterface {
    public:
        ReorderedFileWriter(const std::string& metadata_file, const std::string& data_file, uint32_t num_levels)
            : metadata_file(metadata_file), data_files{data_file}, num_levels(num_levels) {}

        ReorderedFileWriter(const std::string& metadata_file, const std::vector<std::string>& data_files, const std::vector<uint64_t>& file_budgets, uint32_t num_levels)
            : metadata_file(metadata_file), data_files(data_files), file_budgets(file_budgets), num_levels(num_levels) {}

        std::vector<uint32_t> write_level_components(const std::vector<std::vector<uint8_t*>>& level_components, const std::vector<std::vector<uint32_t>>& level_sizes) const {
            if(level_components.empty() || level_components[0].empty() || level_sizes.empty() || level_sizes[0].empty()){
                return std::vector<uint32_t>(num_levels, 0);
            }
            if(data_files.empty()){
                std::cerr << "No reordered output file is provided." << std::endl;
                exit(-1);
            }

            const uint8_t * buffer = level_components[0][0];
            const uint64_t total_size = level_sizes[0][0];
            uint64_t written_bytes = 0;
            for(size_t i = 0; i < data_files.size(); i++){
                uint64_t current_size = 0;
                if(i + 1 < data_files.size()){
                    if(i >= file_budgets.size()){
                        std::cerr << "Missing budget for output file " << i << std::endl;
                        exit(-1);
                    }
                    current_size = std::min<uint64_t>(file_budgets[i], total_size - written_bytes);
                }
                else{
                    current_size = total_size - written_bytes;
                }

                FILE * file = fopen(data_files[i].c_str(), "wb");
                if(file == NULL){
                    std::cerr << "Cannot open output file " << data_files[i] << std::endl;
                    exit(-1);
                }
                if(current_size){
                    fwrite(buffer + written_bytes, 1, current_size, file);
                }
                fclose(file);
                written_bytes += current_size;
            }

            if(written_bytes != total_size){
                std::cerr << "Output budgets exceed available files for reordered data." << std::endl;
                exit(-1);
            }
            return std::vector<uint32_t>(num_levels, 1);
        }

        void write_metadata(uint8_t const * metadata, uint32_t size) const {
            FILE * file = fopen(metadata_file.c_str(), "wb");
            fwrite(metadata, 1, size, file);
            fclose(file);
        }

        void print() const {
            std::cout << "Reordered file writer." << std::endl;
        }

    private:
        std::string metadata_file;
        std::vector<std::string> data_files;
        std::vector<uint64_t> file_budgets;
        uint32_t num_levels;
    };
}

#endif
