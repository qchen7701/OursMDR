#include <mpi.h>

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <vector>

#include "Refactor/Refactor.hpp"
#include "utils.hpp"

using namespace std;

namespace {

bool ensure_directory(const string& path) {
    if(path.empty()) return true;
    string normalized = path;
    if(normalized.back() == '/') normalized.pop_back();
    if(normalized.empty()) return true;

    size_t pos = 0;
    if(normalized[0] == '/') pos = 1;

    while(true) {
        pos = normalized.find('/', pos);
        const string current = (pos == string::npos) ? normalized : normalized.substr(0, pos);
        if(!current.empty()) {
            if(mkdir(current.c_str(), 0755) != 0 && errno != EEXIST) return false;
        }
        if(pos == string::npos) break;
        pos += 1;
    }
    return true;
}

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

vector<uint32_t> parse_local_dims(char** argv, int& argi) {
    vector<uint32_t> dims(3, 0);
    for(int i = 0; i < 3; i++) dims[i] = static_cast<uint32_t>(strtoul(argv[argi++], NULL, 10));
    return dims;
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

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank = 0;
    int world_size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    if(argc < 13) {
        if(rank == 0) {
            cerr << "Usage: " << argv[0]
                 << " <data_file> <num_level> <num_bitplanes> <local_nx> <local_ny> <local_nz> <px> <py> <pz> <metadata_root> <num_data_files> <data_root_0> ... <data_root_n-1> <budget_0> ... <budget_n-2>" << endl;
        }
        MPI_Finalize();
        return 1;
    }

    int argi = 1;
    const string data_file = argv[argi++];
    const int target_level = atoi(argv[argi++]);
    int num_bitplanes = atoi(argv[argi++]);
    const vector<uint32_t> local_dims = parse_local_dims(argv, argi);
    const vector<int> proc_grid = parse_proc_grid(argv, argi);
    const string metadata_root = argv[argi++];
    const int num_data_files = atoi(argv[argi++]);
    if(num_data_files <= 0) {
        if(rank == 0) cerr << "num_data_files must be positive." << endl;
        MPI_Finalize();
        return 1;
    }
    if(argc - argi < 2 * num_data_files - 1) {
        if(rank == 0) cerr << "Not enough data roots/budgets are provided." << endl;
        MPI_Finalize();
        return 1;
    }
    vector<string> data_roots(num_data_files);
    for(int i = 0; i < num_data_files; i++) data_roots[i] = argv[argi++];
    vector<uint64_t> budgets;
    budgets.reserve(max(0, num_data_files - 1));
    for(int i = 0; i < num_data_files - 1; i++) budgets.push_back(strtoull(argv[argi++], NULL, 10));

    if(num_bitplanes % 2 == 1) {
        num_bitplanes += 1;
        if(rank == 0) cout << "Adjusted num_bitplanes to " << num_bitplanes << " for negabinary encoding." << endl;
    }
    if(num_bitplanes > 32) {
        num_bitplanes = 32;
        if(rank == 0) cout << "Clamped num_bitplanes to 32 for single-precision input." << endl;
    }

    const int expected_ranks = proc_grid[0] * proc_grid[1] * proc_grid[2];
    if(proc_grid[0] <= 0 || proc_grid[1] <= 0 || proc_grid[2] <= 0 || expected_ranks != world_size) {
        if(rank == 0) {
            cerr << "Process grid mismatch: px*py*pz = " << expected_ranks
                 << ", but MPI world size = " << world_size << endl;
        }
        MPI_Finalize();
        return 1;
    }

    size_t num_elements = 0;
    auto data = MGARD::readfile<float>(data_file.c_str(), num_elements);
    const size_t expected_elements = static_cast<size_t>(local_dims[0]) * local_dims[1] * local_dims[2];
    if(num_elements != expected_elements) {
        cerr << "Rank " << rank << ": input file element count = " << num_elements
             << ", expected local_nx*local_ny*local_nz = " << expected_elements << endl;
        MPI_Abort(MPI_COMM_WORLD, 2);
        return 2;
    }

    const vector<int> coords = rank_to_coords(rank, proc_grid);
    const vector<uint64_t> global_dims = {
        static_cast<uint64_t>(local_dims[0]) * proc_grid[0],
        static_cast<uint64_t>(local_dims[1]) * proc_grid[1],
        static_cast<uint64_t>(local_dims[2]) * proc_grid[2]
    };

    if(!ensure_directory(metadata_root)) {
        cerr << "Rank " << rank << ": failed to create metadata root " << metadata_root << endl;
        MPI_Abort(MPI_COMM_WORLD, 3);
        return 3;
    }
    for(size_t i = 0; i < data_roots.size(); i++) {
        if(!ensure_directory(data_roots[i])) {
            cerr << "Rank " << rank << ": failed to create data root " << data_roots[i] << endl;
            MPI_Abort(MPI_COMM_WORLD, 3);
            return 3;
        }
    }

    const string metadata_file = rank_file_path(metadata_root, "metadata", rank, world_size);
    vector<string> reordered_files(num_data_files);
    for(int i = 0; i < num_data_files; i++) {
        reordered_files[i] = rank_file_path(data_roots[i], "data" + to_string(i), rank, world_size);
    }

    if(rank == 0) {
        cout << "Weak scaling refactor configuration" << endl;
        cout << "  MPI ranks: " << world_size << endl;
        cout << "  Process grid: " << proc_grid[0] << " x " << proc_grid[1] << " x " << proc_grid[2] << endl;
        cout << "  Local block dims: " << local_dims[0] << " x " << local_dims[1] << " x " << local_dims[2] << endl;
        cout << "  Global logical dims: " << global_dims[0] << " x " << global_dims[1] << " x " << global_dims[2] << endl;
        cout << "  Input block file replicated on every rank: " << data_file << endl;
        cout << "  Metadata root: " << metadata_root << endl;
        for(int i = 0; i < num_data_files; i++) {
            cout << "  Data root " << i << ": " << data_roots[i] << endl;
        }
    }

    using T = float;
    using T_stream = uint32_t;
    auto decomposer = MDR::MGARDOrthoganalDecomposer<T>();
    auto interleaver = MDR::DirectInterleaver<T>();
    auto encoder = MDR::NegaBinaryBPEncoder<T, T_stream>();
    auto compressor = MDR::AdaptiveLevelCompressor(32);
    auto collector = MDR::SquaredErrorCollector<T>();
    auto writer = MDR::ReorderedFileWriter(metadata_file, reordered_files, budgets, target_level + 1);
    auto refactor = MDR::ComposedRefactor<T, decltype(decomposer), decltype(interleaver),
        decltype(encoder), decltype(compressor), decltype(collector), decltype(writer)>(
        decomposer, interleaver, encoder, compressor, collector, writer);

    MPI_Barrier(MPI_COMM_WORLD);
    const double local_start = MPI_Wtime();
    refactor.refactor(data.data(), local_dims, target_level, num_bitplanes);
    const double local_elapsed = MPI_Wtime() - local_start;

    double min_elapsed = 0.0;
    double max_elapsed = 0.0;
    double sum_elapsed = 0.0;
    MPI_Reduce(&local_elapsed, &min_elapsed, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_elapsed, &max_elapsed, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_elapsed, &sum_elapsed, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    cout << "Rank " << rank << " coords=(" << coords[0] << ", " << coords[1] << ", " << coords[2]
         << ") wrote " << metadata_file;
    for(size_t i = 0; i < reordered_files.size(); i++) {
        cout << ((i == 0) ? " and " : ", ") << reordered_files[i];
    }
    cout
         << " in " << local_elapsed << " s" << endl;

    if(rank == 0) {
        cout << "Weak scaling refactor timings across " << world_size << " ranks:" << endl;
        cout << "  min = " << min_elapsed << " s" << endl;
        cout << "  avg = " << (sum_elapsed / world_size) << " s" << endl;
        cout << "  max = " << max_elapsed << " s" << endl;
    }

    MPI_Finalize();
    return 0;
}
