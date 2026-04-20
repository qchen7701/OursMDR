#include <mpi.h>

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Reconstructor/Reconstructor.hpp"
#include "utils.hpp"

using namespace std;

namespace {

string rank_directory(const string& output_root, int rank, int world_size) {
    ostringstream oss;
    const int width = static_cast<int>(to_string(world_size - 1).size());
    oss << output_root << "/rank_" << setw(width) << setfill('0') << rank;
    return oss.str();
}

string rank_file_path(const string& root, const string& stem, int rank, int world_size) {
    ostringstream oss;
    const int width = static_cast<int>(to_string(world_size - 1).size());
    oss << root << "/" << stem << "_rank_" << setw(width) << setfill('0') << rank << ".bin";
    return oss.str();
}

vector<int> parse_proc_grid(char** argv, int& argi) {
    vector<int> dims(3, 0);
    for(int i = 0; i < 3; i++) dims[i] = atoi(argv[argi++]);
    return dims;
}

vector<int> rank_to_coords(int rank, const vector<int>& grid_dims) {
    vector<int> coords(3, 0);
    coords[0] = rank % grid_dims[0];
    coords[1] = (rank / grid_dims[0]) % grid_dims[1];
    coords[2] = rank / (grid_dims[0] * grid_dims[1]);
    return coords;
}

template <class T, class Reconstructor>
void evaluate(const vector<T>& data, const vector<double>& tolerance, Reconstructor reconstructor, int rank) {
    for(size_t i = 0; i < tolerance.size(); i++) {
        cout << "Rank " << rank << " start reconstruction for tolerance " << tolerance[i] << endl;
        const double start = MPI_Wtime();
        auto reconstructed_data = reconstructor.progressive_reconstruct(tolerance[i], -1);
        const double elapsed = MPI_Wtime() - start;
        cout << "Rank " << rank << " reconstruct time: " << elapsed << " s" << endl;
        MGARD::print_statistics(data.data(), reconstructed_data, data.size());
    }
}

template <class T, class Decomposer, class Interleaver, class Encoder, class Compressor, class ErrorEstimator, class SizeInterpreter, class Retriever>
void test(const string& filename, const vector<double>& tolerance, Decomposer decomposer, Interleaver interleaver, Encoder encoder, Compressor compressor, ErrorEstimator estimator, SizeInterpreter interpreter, Retriever retriever, int rank) {
    auto reconstructor = MDR::ComposedReconstructor<T, Decomposer, Interleaver, Encoder, Compressor, SizeInterpreter, ErrorEstimator, Retriever>(
        decomposer, interleaver, encoder, compressor, interpreter, retriever);
    cout << "Rank " << rank << " loading metadata" << endl;
    reconstructor.load_metadata();

    size_t num_elements = 0;
    auto data = MGARD::readfile<T>(filename.c_str(), num_elements);
    evaluate(data, tolerance, reconstructor, rank);
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank = 0;
    int world_size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    if(argc < 11) {
        if(rank == 0) {
            cerr << "Usage: " << argv[0]
                 << " <data_file> <error_mode> <num_tolerance> <tol_0> ... <tol_n-1> <s> <px> <py> <pz> <metadata_root> <num_data_files> <data_root_0> ... <data_root_n-1>" << endl;
        }
        MPI_Finalize();
        return 1;
    }

    int argi = 1;
    const string filename = argv[argi++];
    const int error_mode = atoi(argv[argi++]);
    const int num_tolerance = atoi(argv[argi++]);
    vector<double> tolerance(num_tolerance, 0);
    for(int i = 0; i < num_tolerance; i++) tolerance[i] = atof(argv[argi++]);
    const double s = atof(argv[argi++]);
    const vector<int> proc_grid = parse_proc_grid(argv, argi);
    const string metadata_root = argv[argi++];
    const int num_data_files = atoi(argv[argi++]);
    if(num_data_files <= 0) {
        if(rank == 0) cerr << "num_data_files must be positive." << endl;
        MPI_Finalize();
        return 1;
    }
    if(argc - argi < num_data_files) {
        if(rank == 0) cerr << "Not enough data roots are provided." << endl;
        MPI_Finalize();
        return 1;
    }
    vector<string> data_roots(num_data_files);
    for(int i = 0; i < num_data_files; i++) data_roots[i] = argv[argi++];

    const int expected_ranks = proc_grid[0] * proc_grid[1] * proc_grid[2];
    if(proc_grid[0] <= 0 || proc_grid[1] <= 0 || proc_grid[2] <= 0 || expected_ranks != world_size) {
        if(rank == 0) {
            cerr << "Process grid mismatch: px*py*pz = " << expected_ranks
                 << ", but MPI world size = " << world_size << endl;
        }
        MPI_Finalize();
        return 1;
    }

    const vector<int> coords = rank_to_coords(rank, proc_grid);
    const string metadata_file = rank_file_path(metadata_root, "metadata", rank, world_size);
    vector<string> reordered_files(num_data_files);
    for(int i = 0; i < num_data_files; i++) {
        reordered_files[i] = rank_file_path(data_roots[i], "data" + to_string(i), rank, world_size);
    }

    int num_levels = 0;
    int num_dims = 0;
    vector<uint64_t> global_dims(3, 0);
    {
        size_t num_bytes = 0;
        auto metadata = MGARD::readfile<uint8_t>(metadata_file.c_str(), num_bytes);
        assert(num_bytes > num_dims * sizeof(uint32_t) + 2);
        num_dims = metadata[0];
        num_levels = metadata[num_dims * sizeof(uint32_t) + 1];
        const size_t original_offset = 1;
        const uint32_t* local_dims_ptr = reinterpret_cast<const uint32_t*>(metadata.data() + original_offset);
        if(num_dims == 3) {
            global_dims[0] = static_cast<uint64_t>(local_dims_ptr[0]) * proc_grid[0];
            global_dims[1] = static_cast<uint64_t>(local_dims_ptr[1]) * proc_grid[1];
            global_dims[2] = static_cast<uint64_t>(local_dims_ptr[2]) * proc_grid[2];
        }
    }

    if(rank == 0) {
        cout << "Weak scaling reconstructor configuration" << endl;
        cout << "  MPI ranks: " << world_size << endl;
        cout << "  Process grid: " << proc_grid[0] << " x " << proc_grid[1] << " x " << proc_grid[2] << endl;
        if(num_dims == 3) {
            cout << "  Global logical dims: " << global_dims[0] << " x " << global_dims[1] << " x " << global_dims[2] << endl;
        }
        cout << "  Metadata root: " << metadata_root << endl;
        for(int i = 0; i < num_data_files; i++) {
            cout << "  Data root " << i << ": " << data_roots[i] << endl;
        }
        cout << "  Original data file replicated on every rank: " << filename << endl;
    }

    using T = float;
    using T_stream = uint32_t;
    auto decomposer = MDR::MGARDOrthoganalDecomposer<T>();
    auto interleaver = MDR::DirectInterleaver<T>();
    auto encoder = MDR::NegaBinaryBPEncoder<T, T_stream>();
    auto compressor = MDR::AdaptiveLevelCompressor(32);
    auto retriever = MDR::ReorderedFileRetriever(metadata_file, reordered_files);

    MPI_Barrier(MPI_COMM_WORLD);
    const double local_start = MPI_Wtime();
    switch(error_mode) {
        case 1: {
            auto estimator = MDR::SNormErrorEstimator<T>(num_dims, num_levels - 1, s);
            auto interpreter = MDR::NegaBinaryGreedyBasedSizeInterpreter<MDR::SNormErrorEstimator<T>>(estimator);
            test<T>(filename, tolerance, decomposer, interleaver, encoder, compressor, estimator, interpreter, retriever, rank);
            break;
        }
        default: {
            auto estimator = MDR::MaxErrorEstimatorOB<T>(num_dims);
            auto interpreter = MDR::SignExcludeGreedyBasedSizeInterpreter<MDR::MaxErrorEstimatorOB<T>>(estimator);
            test<T>(filename, tolerance, decomposer, interleaver, encoder, compressor, estimator, interpreter, retriever, rank);
            break;
        }
    }
    const double local_elapsed = MPI_Wtime() - local_start;

    double min_elapsed = 0.0;
    double max_elapsed = 0.0;
    double sum_elapsed = 0.0;
    MPI_Reduce(&local_elapsed, &min_elapsed, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_elapsed, &max_elapsed, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_elapsed, &sum_elapsed, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    cout << "Rank " << rank << " coords=(" << coords[0] << ", " << coords[1] << ", " << coords[2]
         << ") reconstructed from " << metadata_file;
    for(size_t i = 0; i < reordered_files.size(); i++) {
        cout << ((i == 0) ? " and " : ", ") << reordered_files[i];
    }
    cout << " in " << local_elapsed << " s" << endl;

    if(rank == 0) {
        cout << "Weak scaling reconstruction timings across " << world_size << " ranks:" << endl;
        cout << "  min = " << min_elapsed << " s" << endl;
        cout << "  avg = " << (sum_elapsed / world_size) << " s" << endl;
        cout << "  max = " << max_elapsed << " s" << endl;
    }

    MPI_Finalize();
    return 0;
}
