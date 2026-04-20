# Multi-precision data refactoring framework
Project: ESAMR (Enabling Scalable Analysis using Multi-precision Refactoring)<br />
Sponsor: ORNL LDRD<br />
Authors: Xin Liang, Jieyang Chen, Lipeng Wan, Ben Whitney, Qian Gong<br />
Supervisors: Scott Klasky, Rick Archibald<br />

# Installation
git clone https://github.com/lxAltria/Multiprecision-data-refactoring.git<br />
cd Multiprecision-data-refactoring<br />
./build_script.sh<br />

# Usage
cd build<br />
mkdir -p refactored_data<br />
Refactor: ./test/test_refactor $data_file $num_level $num_bitplanes $num_dims $dim0 $dim1 $dim2 $metadata_file $num_output_files $output_file_0 ... $output_file_n-1 $budget_0 ... $budget_n-2<br />
Single output file:<br />
./test/test_refactor ../external/SZ3/data/Uf48.bin.dat 4 32 3 100 500 500 refactored_data/metadata.bin 1 refactored_data/reordered.bin<br />
Three output files with budgets on the first two files:<br />
./test/test_refactor ../external/SZ3/data/Uf48.bin.dat 4 32 3 100 500 500 refactored_data/metadata.bin 3 refactored_data/reordered.0.bin refactored_data/reordered.1.bin refactored_data/reordered.2.bin 1048576 2097152<br />
Retrieval: ./test/test_retrieval $data_file $error_mode $error $s<br />
./test/test_reconstructor ../external/SZ3/data/Uf48.bin.dat 0 1 1.0 0 refactored_data/metadata.bin 3 refactored_data/reordered.0.bin refactored_data/reordered.1.bin refactored_data/reordered.2.bin<br />

# Notes and Parameters
During refactoring, metadata path and reordered file paths are provided from command line. Need to create the target directory before writing.<br />
data_file: path to input date file.<br />
num_levels: number of target decomposition levels.<br />
num_bitplanes: number of bitplanes for each level.<br />
num_dims: number of dimensions.<br />
metadata_file: metadata output/input path used by both refactor and reconstructor.<br />
num_output_files / num_input_files: number of reordered data files.<br />
budget_i: byte budget for file i, only needed for the first n-1 files during refactor; the remaining bytes are written to the last file.<br />
Option: options of encoder/decomposer/retrieval etc. are changeable, but not supported in commandline for now (see these components in different folders of include and alter the options in test/test_refactor.cpp and test/test_reconstruct.cpp)<br />
error mode: error metric during retreival (see include/error_est.hpp)<br />
0: max error, i.e. L-infty<br />
1: squared error, i.e. L-2<br />
