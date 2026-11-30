// fet_cooccurrence: pairwise Fisher's exact test between presence/absence variants (VCF)
// CPU (OpenMP) + GPU (OpenCL) implementation. Version 1.4

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <ctime>
#include <cmath>
#ifdef __APPLE__
#include <OpenCL/cl.h>
#else
#include <CL/cl.h>
#endif
#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <cctype>
#include <omp.h>
#include <algorithm>
#include <boost/math/distributions/hypergeometric.hpp>
#include <boost/math/special_functions/log1p.hpp>

#define P_VALUE_THRESHOLD 0.001  // P-value threshold
#define MIN_COUNT 1              // Minimum count to filter variants
#define BATCH_SIZE 2048          // Number of variants to process in a batch

int NUM_THREADS = omp_get_max_threads();

using namespace std;

// Function to check OpenCL errors
void check_error(cl_int err, const char *operation) {
    if (err != CL_SUCCESS) {
        cerr << "Error during operation '" << operation << "': " << err << endl;
        exit(EXIT_FAILURE);
    }
}

// Function to clean non-printable characters from tokens
void clean_token(char *token) {
    char *src = token;
    while (*src) {
        if (!isprint(static_cast<unsigned char>(*src)) || *src == '\n' || *src == '\r') {
            *src = '\0';
            break;
        }
        src++;
    }
}

// Function to join a vector of strings with a delimiter
string join(const vector<string>& vec, char delimiter) {
    ostringstream oss;
    if (!vec.empty()) {
        oss << vec[0];
        for (size_t i = 1; i < vec.size(); ++i) {
            oss << delimiter << vec[i];
        }
    }
    return oss.str();
}

// Function to load VCF data into memory
void load_vcf_data(const char *vcf_filename, int biallelic_only, vector<int> &variant_positions, vector<string> &variant_ids, vector<string> &sample_names, vector<int> &variant_data, vector<int> &variant_non_zero_counts, int &num_variants, int &num_samples) {
    ifstream file(vcf_filename);
    if (!file.is_open()) {
        cerr << "Error opening VCF file." << endl;
        exit(EXIT_FAILURE);
    }

    variant_positions.clear();
    variant_ids.clear();
    sample_names.clear();
    variant_non_zero_counts.clear();
    variant_data.clear();

    string line;
    bool samples_parsed = false;
    while (getline(file, line)) {
        if (line.substr(0, 6) == "#CHROM") {
            // Parse sample names
            stringstream ss(line);
            string token;
            // Read the first 9 columns
            for (int col = 0; col < 9; col++) {
                getline(ss, token, '\t');
            }
            // Read sample names
            while (getline(ss, token, '\t')) {
                sample_names.push_back(token);
            }
            num_samples = sample_names.size();
            samples_parsed = true;
            continue;
        }
        if (line[0] == '#') continue;

        if (!samples_parsed) {
            cerr << "Error: Sample names not found in VCF header." << endl;
            exit(EXIT_FAILURE);
        }

        // Tokenize the line
        stringstream ss(line);
        string fields[9];
        // Read the first 9 columns
        for (int col = 0; col < 9; col++) {
            if (!getline(ss, fields[col], '\t')) {
                cerr << "Error parsing VCF file." << endl;
                exit(EXIT_FAILURE);
            }
        }

        // Check for biallelic variants
        if (biallelic_only) {
            string &alt_field = fields[4];
            if (alt_field.find(',') != string::npos) {
                continue;  // Skip multiallelic variants
            }
        }

        int pos = stoi(fields[1]);
        variant_positions.push_back(pos);
        variant_ids.push_back(fields[2]); // Store variant ID

        variant_non_zero_counts.push_back(0);

        int variant_index = variant_positions.size() - 1;

        if (variant_index == 0) {
            // First variant, initialize variant_data
            variant_data.resize(num_samples);
        } else {
            variant_data.resize(variant_data.size() + num_samples);
        }

        int *genotype_buffer = &variant_data[variant_index * num_samples];

        string sample_field;
        int sample_index = 0;
        while (getline(ss, sample_field, '\t') && sample_index < num_samples) {
            clean_token(&sample_field[0]);  // Clean token to remove special characters
            if (!sample_field.empty()) {
                if (sample_field[0] == '0') {
                    genotype_buffer[sample_index] = 0;  // Reference allele
                } else if (sample_field[0] >= '1' && sample_field[0] <= '4') {
                    genotype_buffer[sample_index] = 1;  // Any alternate allele
                    variant_non_zero_counts[variant_index]++;
                } else {
                    genotype_buffer[sample_index] = -1;  // Missing data
                }
            } else {
                genotype_buffer[sample_index] = -1;  // Missing data
            }

            sample_index++;
        }
    }

    file.close();

    num_variants = variant_positions.size();

    if (num_variants == 0 || num_samples == 0) {
        cerr << "Error: No variants or samples found in the VCF file." << endl;
        exit(EXIT_FAILURE);
    }
}

// Function to calculate Fisher's exact test using Boost
double fisher_test(unsigned a, unsigned b, unsigned c, unsigned d) {
    using namespace boost::math;
    unsigned N = a + b + c + d;
    unsigned r = a + c;
    unsigned n = c + d;
    unsigned max_for_k = std::min(r, n);
    unsigned min_for_k = (r + n > N) ? r + n - N : 0;
    hypergeometric_distribution<double> hgd(r, n, N);
    double cutoff = pdf(hgd, c);
    double tmp_p = 0.0;
    for (unsigned k = min_for_k; k <= max_for_k; ++k) {
        double p = pdf(hgd, k);
        if (p <= cutoff) tmp_p += p;
    }
    return tmp_p;
}

// Function to calculate the odds ratio
double odds_ratio(unsigned a, unsigned b, unsigned c, unsigned d) {
    if (b == 0 || c == 0) return 0.0;
    return ((double)a * d) / (b * c);
}

// Function to calculate the confidence interval
void confidence_interval(unsigned a, unsigned b, unsigned c, unsigned d, double &ci_lower, double &ci_upper) {
    double or_value = odds_ratio(a, b, c, d);
    if (or_value == 0.0) {
        ci_lower = 0.0;
        ci_upper = 0.0;
        return;
    }
    double se_log_or = sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
    double z = 1.96; // 95% confidence interval
    ci_lower = exp(log(or_value) - z * se_log_or);
    ci_upper = exp(log(or_value) + z * se_log_or);
}

// Function to adjust p-values using Bonferroni correction
double bonferroni_adjustment(double p_value, uint64_t total_tests) {
    return std::min(1.0, p_value * total_tests);
}

// Function to print the progress bar
void print_progress(double progress) {
    int bar_width = 50;
    cout << "[";
    int pos = static_cast<int>(bar_width * progress);
    for (int i = 0; i < bar_width; ++i) {
        if (i < pos) cout << "=";
        else if (i == pos) cout << ">";
        else cout << " ";
    }
    cout << "] " << static_cast<int>(progress * 100.0) << " %\r";
    cout.flush();
}

// OpenCL kernel. Genotypes are stored as bit sets (presence and validity), so a
// 2x2 table needs only a few popcount operations. The kernel also computes a
// conservative Fisher p-value; only pairs that may be significant are returned
// to the host, which recomputes them exactly with Boost.
const char *kernel_source =
"#ifdef USE_FP64\n"
"#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
"typedef double real;\n"
"#else\n"
"typedef float real;\n"
"#endif\n"
"__kernel void cooccurrence_kernel(\n"
"    __global const ulong* present,\n"
"    __global const ulong* valid,\n"
"    __global const int* counts,\n"
"    __global const real* lf,\n"
"    __global const int* pos,\n"
"    const int split,\n"
"    __global int* cand,\n"
"    __global real* pvals,\n"
"    __global volatile int* cand_count,\n"
"    const int words,\n"
"    const int row0, const int nrows,\n"
"    const int col0, const int ncols,\n"
"    const int same_block,\n"
"    const int min_count,\n"
"    const int cap,\n"
"    const real threshold,\n"
"    const real tol)\n"
"{\n"
"    int c_ = get_global_id(0);\n"
"    int r_ = get_global_id(1);\n"
"    if (c_ >= ncols || r_ >= nrows) return;\n"
"    int i = row0 + r_;\n"
"    int j = col0 + c_;\n"
"    if (same_block && j <= i) return;\n"
"    if (counts[i] < min_count || counts[j] < min_count) return;\n"
"    if (split >= 0 && ((pos[i] < split) == (pos[j] < split))) return;\n"
"    int a = 0, b = 0, c = 0, nv = 0;\n"
"    for (int w = 0; w < words; w++) {\n"
"        ulong pi = present[(long)i * words + w], pj = present[(long)j * words + w];\n"
"        ulong vi = valid[(long)i * words + w],   vj = valid[(long)j * words + w];\n"
"        a  += popcount(pi & pj);\n"
"        b  += popcount(pi & vj & ~pj);\n"
"        c  += popcount(pj & vi & ~pi);\n"
"        nv += popcount(vi & vj);\n"
"    }\n"
"    int d = nv - a - b - c;\n"
"    int N = nv, r = a + c, n = c + d;\n"
"    int kmin = (r + n > N) ? r + n - N : 0;\n"
"    int kmax = min(r, n);\n"
"    real base = lf[N - r] + lf[r] + lf[n] + lf[N - n] - lf[N];\n"
"    real lcut = base - lf[c] - lf[r - c] - lf[n - c] - lf[N - r - n + c];\n"
"    real cutoff = exp(lcut);\n"
"    int keep = 0;\n"
"    real pv0 = 0, pv1 = 0;\n"
"    if (cutoff < threshold) {\n"
"        real lim = lcut + tol;\n"
"        real p = 0, ps = 0;\n"
"        for (int k = kmin; k <= kmax; k++) {\n"
"            real lp = base - lf[k] - lf[r - k] - lf[n - k] - lf[N - r - n + k];\n"
"            if (lp <= lim) { real e = exp(lp); p += e; if (lp <= lcut - tol) ps += e; }\n"
"        }\n"
"        keep = (p < threshold);\n"
"        pv0 = p; pv1 = ps + cutoff;\n"
"    }\n"
"    if (keep) {\n"
"        int pos = atomic_inc(cand_count);\n"
"        if (pos < cap) {\n"
"            cand[6 * pos] = i; cand[6 * pos + 1] = j;\n"
"            cand[6 * pos + 2] = a; cand[6 * pos + 3] = b;\n"
"            cand[6 * pos + 4] = c; cand[6 * pos + 5] = d;\n"
"            pvals[2 * pos] = pv0; pvals[2 * pos + 1] = pv1;\n"
"        }\n"
"    }\n"
"}\n";

int main(int argc, char *argv[]) {
    if (argc < 3) {
        cout << "Usage: " << argv[0] << " <vcf_file> <output_file> [--biallelic-only] [--samples] [--split-pos N] [--max-p P]" << endl;
        return 1;
    }

    const char *vcf_filename = argv[1];
    const char *output_filename = argv[2];
    int biallelic_only = 0;
    bool output_samples = false;
    double max_p = P_VALUE_THRESHOLD;   // only pairs with p < max_p are reported
    int split_pos = -1;   // >= 0: only compare variants with POS < N against POS >= N

    // Check optional arguments
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--biallelic-only") == 0) {
            biallelic_only = 1;
        } else if (strcmp(argv[i], "--samples") == 0) {
            output_samples = true;
        } else if (strcmp(argv[i], "--max-p") == 0 && i + 1 < argc) {
            max_p = atof(argv[++i]);
            if (!(max_p > 0.0 && max_p <= 1.0)) { cerr << "--max-p requires a value in (0, 1]" << endl; return 1; }
        } else if (strcmp(argv[i], "--split-pos") == 0 && i + 1 < argc) {
            split_pos = atoi(argv[++i]);
            if (split_pos < 0) { cerr << "--split-pos requires a non-negative integer" << endl; return 1; }
        } else {
            cerr << "Unknown option: " << argv[i] << endl;
            return 1;
        }
    }

    time_t start_time = time(nullptr);

    // Load VCF data into memory
    vector<int> variant_positions;
    vector<string> variant_ids;
    vector<string> sample_names;
    vector<int> variant_data;
    vector<int> variant_non_zero_counts;
    int num_variants = 0;
    int num_samples = 0;

    cout << "Loading variant data into memory..." << endl;
    time_t file_read_start_time = time(nullptr);
    load_vcf_data(vcf_filename, biallelic_only, variant_positions, variant_ids, sample_names, variant_data, variant_non_zero_counts, num_variants, num_samples);
    time_t file_read_end_time = time(nullptr);
    cout << "Finished loading variant data into memory." << endl;
    cout << "Input file read time: " << (file_read_end_time - file_read_start_time) << " seconds" << endl << endl;

    uint64_t total_comparisons = static_cast<uint64_t>(num_variants) * (num_variants - 1) / 2;
    if (split_pos >= 0) {
        uint64_t n_low = 0;
        for (int v = 0; v < num_variants; v++) if (variant_positions[v] < split_pos) n_low++;
        total_comparisons = n_low * (static_cast<uint64_t>(num_variants) - n_low);
    }

    // Print initial information
    cout << "\nAuthor: Roberto C. Torres, PhD" << endl;
    cout << "e-mail: torres.roberto.c@gmail.com" << endl;
    cout << "Created: October 9, 2024" << endl;
    cout << "\nStart time: " << ctime(&start_time) << endl;
    cout << "\nNumber of variants: " << num_variants << endl;
    cout << "Number of samples: " << num_samples << endl;
    cout << "Total comparisons: " << total_comparisons << endl;

    // Bit-pack genotypes: 'present' (genotype >= 1) and 'valid' (not missing)
    const int words = (num_samples + 63) / 64;
    vector<cl_ulong> present((size_t)num_variants * words, 0), valid((size_t)num_variants * words, 0);
    #pragma omp parallel for schedule(static)
    for (int v = 0; v < num_variants; v++) {
        const int *g = &variant_data[(size_t)v * num_samples];
        for (int s = 0; s < num_samples; s++) {
            if (g[s] != -1) valid[(size_t)v * words + s / 64] |= (cl_ulong)1 << (s % 64);
            if (g[s] >= 1)  present[(size_t)v * words + s / 64] |= (cl_ulong)1 << (s % 64);
        }
    }

    // Prepare OpenCL
    cl_int err;
    cl_platform_id platform;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;

    err = clGetPlatformIDs(1, &platform, nullptr);
    check_error(err, "Getting platform IDs");

    err = clGetDeviceIDs(platform, CL_DEVICE_TYPE_GPU, 1, &device, nullptr);
    if (err == CL_DEVICE_NOT_FOUND) {
        cout << "No GPU found, trying CPU..." << endl;
        err = clGetDeviceIDs(platform, CL_DEVICE_TYPE_CPU, 1, &device, nullptr);
        check_error(err, "Getting device IDs (CPU)");
    } else {
        check_error(err, "Getting device IDs (GPU)");
    }

    char dev_name[256] = {0};
    clGetDeviceInfo(device, CL_DEVICE_NAME, sizeof(dev_name), dev_name, nullptr);
    char dev_ext[8192] = {0};
    clGetDeviceInfo(device, CL_DEVICE_EXTENSIONS, sizeof(dev_ext), dev_ext, nullptr);
    bool use_fp64 = strstr(dev_ext, "cl_khr_fp64") != nullptr || strstr(dev_ext, "cl_amd_fp64") != nullptr;
    cout << "OpenCL device: " << dev_name << (use_fp64 ? " (double precision)" : " (single precision)") << endl;

    context = clCreateContext(nullptr, 1, &device, nullptr, nullptr, &err);
    check_error(err, "Creating context");

    queue = clCreateCommandQueue(context, device, 0, &err);
    check_error(err, "Creating command queue");

    cl_program program = clCreateProgramWithSource(context, 1, &kernel_source, nullptr, &err);
    check_error(err, "Creating program");

    const char *build_opts = use_fp64 ? "-DUSE_FP64" : "";
    err = clBuildProgram(program, 1, &device, build_opts, nullptr, nullptr);
    if (err != CL_SUCCESS) {
        size_t log_size;
        clGetProgramBuildInfo(program, device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &log_size);
        vector<char> log(log_size);
        clGetProgramBuildInfo(program, device, CL_PROGRAM_BUILD_LOG, log_size, log.data(), nullptr);
        cout << "Build log:\n" << log.data() << endl;
        return 1;
    }

    cl_kernel kernel = clCreateKernel(program, "cooccurrence_kernel", &err);
    check_error(err, "Creating kernel");

    // log-factorial table (lf[x] = log(x!)) in the precision used by the device
    vector<double> lf_d(num_samples + 2);
    lf_d[0] = 0.0;
    for (int x = 1; x < num_samples + 2; x++) lf_d[x] = lf_d[x - 1] + log((double)x);
    vector<float> lf_f(lf_d.begin(), lf_d.end());
    size_t lf_bytes = use_fp64 ? sizeof(double) * lf_d.size() : sizeof(float) * lf_f.size();
    const void *lf_ptr = use_fp64 ? (const void *)lf_d.data() : (const void *)lf_f.data();

    cl_mem pos_buf = clCreateBuffer(context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, sizeof(int) * variant_positions.size(), variant_positions.data(), &err);
    check_error(err, "Creating buffer for positions");
    cl_mem present_buf = clCreateBuffer(context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, sizeof(cl_ulong) * present.size(), present.data(), &err);
    check_error(err, "Creating buffer for present");
    cl_mem valid_buf = clCreateBuffer(context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, sizeof(cl_ulong) * valid.size(), valid.data(), &err);
    check_error(err, "Creating buffer for valid");
    cl_mem counts_buf = clCreateBuffer(context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, sizeof(int) * variant_non_zero_counts.size(), variant_non_zero_counts.data(), &err);
    check_error(err, "Creating buffer for counts");
    cl_mem lf_buf = clCreateBuffer(context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, lf_bytes, (void *)lf_ptr, &err);
    check_error(err, "Creating buffer for log-factorials");

    const int CAND_CAP = 1 << 20;   // candidate pairs returned per kernel launch
    vector<int> cand((size_t)CAND_CAP * 6);
    cl_mem cand_buf = clCreateBuffer(context, CL_MEM_READ_WRITE, sizeof(int) * cand.size(), nullptr, &err);
    check_error(err, "Creating buffer for candidates");
    cl_mem pvals_buf = clCreateBuffer(context, CL_MEM_READ_WRITE, (use_fp64 ? sizeof(double) : sizeof(float)) * 2 * (size_t)CAND_CAP, nullptr, &err);
    check_error(err, "Creating buffer for candidate p-values");
    vector<double> pv_d(use_fp64 ? (size_t)CAND_CAP * 2 : 0);
    vector<float>  pv_f(use_fp64 ? 0 : (size_t)CAND_CAP * 2);
    cl_mem count_buf = clCreateBuffer(context, CL_MEM_READ_WRITE, sizeof(int), nullptr, &err);
    check_error(err, "Creating buffer for candidate counter");

    // Open output file
    FILE *output_file = fopen(output_filename, "w");
    if (output_file == nullptr) {
        cerr << "Error opening output file." << endl;
        return 1;
    }

    // Write header
    fprintf(output_file, "V1_ID\tV2_ID\tV1_pos\tV2_pos\tDistance\tV1_count\tV2_count\ta\tb\tc\td\tOR\tCILower\tCIUpper\tp-val\tPAdjusted\t-logP_adj");
    if (output_samples) {
        fprintf(output_file, "\tSamples_V1\tSamples_V2");
    }
    fprintf(output_file, "\n");

    omp_set_num_threads(NUM_THREADS);

    // The GPU keeps every pair that may satisfy p < P_VALUE_THRESHOLD (with a
    // safety margin); the exact p-value is then computed on the CPU with Boost.
    const double gpu_threshold = max_p * (use_fp64 ? 1.001 : 2.0);
    const double gpu_tol = use_fp64 ? 1e-7 : 1e-2;   // tolerance on log-probabilities (ties)

    // Blocks lying entirely on one side of --split-pos are not compared with
    // blocks on the same side. Progress is measured in block-pair work units.
    const int num_blocks = (num_variants + BATCH_SIZE - 1) / BATCH_SIZE;
    vector<char> block_side(num_blocks, 2);   // 0: all POS < split, 1: all POS >= split, 2: mixed
    if (split_pos >= 0) {
        for (int bk = 0; bk < num_blocks; bk++) {
            int lo = bk * BATCH_SIZE, hi = std::min(lo + BATCH_SIZE, num_variants);
            bool any_low = false, any_high = false;
            for (int v = lo; v < hi; v++) {
                if (variant_positions[v] < split_pos) any_low = true; else any_high = true;
            }
            block_side[bk] = (any_low && any_high) ? 2 : (any_low ? 0 : 1);
        }
    }
    auto skip_tile = [&](int bi, int bj) {
        return split_pos >= 0 && block_side[bi] != 2 && block_side[bi] == block_side[bj];
    };
    uint64_t work_total = 0, work_done = 0;
    for (int bi = 0; bi < num_blocks; bi++)
        for (int bj = bi; bj < num_blocks; bj++)
            if (!skip_tile(bi, bj)) {
                uint64_t r = std::min(BATCH_SIZE, num_variants - bi * BATCH_SIZE);
                uint64_t c = std::min(BATCH_SIZE, num_variants - bj * BATCH_SIZE);
                work_total += r * c;
            }
    if (work_total == 0) work_total = 1;

    for (int i = 0; i < num_variants; i += BATCH_SIZE) {
      int batch_end_i = std::min(i + BATCH_SIZE, num_variants);
      for (int j = i; j < num_variants; j += BATCH_SIZE) {
        if (skip_tile(i / BATCH_SIZE, j / BATCH_SIZE)) continue;
        int batch_end_j = std::min(j + BATCH_SIZE, num_variants);
        int ncols = batch_end_j - j;
        int same_block = (j == i) ? 1 : 0;

        // Row ranges still to be processed in this block pair
        vector<pair<int,int>> todo;
        todo.push_back(make_pair(i, batch_end_i));
        while (!todo.empty()) {
            pair<int,int> rg = todo.back();
            todo.pop_back();
            int row0 = rg.first, nrows = rg.second - rg.first;

            int zero = 0;
            err = clEnqueueWriteBuffer(queue, count_buf, CL_TRUE, 0, sizeof(int), &zero, 0, nullptr, nullptr);
            check_error(err, "Resetting candidate counter");

            int min_count = MIN_COUNT, cap = CAND_CAP;
            double thr_d = gpu_threshold, tol_d = gpu_tol;
            float thr_f = (float)gpu_threshold, tol_f = (float)gpu_tol;
            int words_arg = words;
            int ai = 0;
            err  = clSetKernelArg(kernel, ai++, sizeof(cl_mem), &present_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &valid_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &counts_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &lf_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &pos_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &split_pos);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &cand_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &pvals_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(cl_mem), &count_buf);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &words_arg);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &row0);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &nrows);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &j);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &ncols);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &same_block);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &min_count);
            err |= clSetKernelArg(kernel, ai++, sizeof(int), &cap);
            if (use_fp64) {
                err |= clSetKernelArg(kernel, ai++, sizeof(double), &thr_d);
                err |= clSetKernelArg(kernel, ai++, sizeof(double), &tol_d);
            } else {
                err |= clSetKernelArg(kernel, ai++, sizeof(float), &thr_f);
                err |= clSetKernelArg(kernel, ai++, sizeof(float), &tol_f);
            }
            check_error(err, "Setting kernel arguments");

            size_t global[2] = { (size_t)ncols, (size_t)nrows };
            err = clEnqueueNDRangeKernel(queue, kernel, 2, nullptr, global, nullptr, 0, nullptr, nullptr);
            check_error(err, "Enqueuing kernel");

            int n_cand = 0;
            err = clEnqueueReadBuffer(queue, count_buf, CL_TRUE, 0, sizeof(int), &n_cand, 0, nullptr, nullptr);
            check_error(err, "Reading candidate counter");

            if (n_cand > CAND_CAP) {
                // Too many candidates for the buffer: split the rows and retry
                if (nrows == 1) { cerr << "Error: candidate buffer overflow." << endl; return 1; }
                int mid = row0 + nrows / 2;
                todo.push_back(make_pair(mid, rg.second));
                todo.push_back(make_pair(row0, mid));
                continue;
            }

            if (n_cand > 0) {
                err = clEnqueueReadBuffer(queue, cand_buf, CL_TRUE, 0, sizeof(int) * (size_t)n_cand * 6, cand.data(), 0, nullptr, nullptr);
                check_error(err, "Reading candidates");
                if (use_fp64) err = clEnqueueReadBuffer(queue, pvals_buf, CL_TRUE, 0, sizeof(double) * (size_t)n_cand * 2, pv_d.data(), 0, nullptr, nullptr);
                else          err = clEnqueueReadBuffer(queue, pvals_buf, CL_TRUE, 0, sizeof(float) * (size_t)n_cand * 2, pv_f.data(), 0, nullptr, nullptr);
                check_error(err, "Reading candidate p-values");
            }

            // Exact statistics for the candidates (Boost), in parallel
            #pragma omp parallel
            {
            string local_out;   // rows are buffered per thread and written once
            #pragma omp for schedule(dynamic, 1024) nowait
            for (int idx = 0; idx < n_cand; idx++) {
                int idx_i = cand[6 * idx];
                int idx_j = cand[6 * idx + 1];
                unsigned a = cand[6 * idx + 2];
                unsigned b = cand[6 * idx + 3];
                unsigned c = cand[6 * idx + 4];
                unsigned d = cand[6 * idx + 5];

                // Use the p-value computed on the GPU (double precision) unless it is
                // too close to the threshold or to a tie, in which case Boost decides.
                double p_value;
                double pg = use_fp64 ? pv_d[2 * idx] : 0.0, pgs = use_fp64 ? pv_d[2 * idx + 1] : 0.0;
                bool gpu_ok = use_fp64 && fabs(pg - pgs) <= 1e-12 * pg &&
                              fabs(pg - max_p) > 1e-6 * max_p;
                if (gpu_ok) p_value = pg; else p_value = fisher_test(a, b, c, d);

                if (p_value < max_p) {
                    double OR = odds_ratio(a, b, c, d);
                    double CI_lower, CI_upper;
                    confidence_interval(a, b, c, d, CI_lower, CI_upper);
                    double PAdjusted = bonferroni_adjustment(p_value, total_comparisons);
                    double logP_adj = (PAdjusted > 0) ? -log10(PAdjusted) : 0;
                    int distance = abs(variant_positions[idx_i] - variant_positions[idx_j]);

                    string samples_v1_str, samples_v2_str;
                    if (output_samples) {
                        vector<string> samples_v1;
                        vector<string> samples_v2;

                        int *genotype_i = &variant_data[(size_t)idx_i * num_samples];
                        int *genotype_j = &variant_data[(size_t)idx_j * num_samples];

                        for (int k = 0; k < num_samples; ++k) {
                            if (genotype_i[k] >= 1) {
                                samples_v1.push_back(sample_names[k]);
                            }
                            if (genotype_j[k] >= 1) {
                                samples_v2.push_back(sample_names[k]);
                            }
                        }

                        samples_v1_str = join(samples_v1, ',');
                        samples_v2_str = join(samples_v2, ',');
                    }

                    // Append the row to the thread-local buffer
                    char row[512];
                    int len = snprintf(row, sizeof(row), "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%u\t%u\t%u\t%u\t%.10f\t%.10f\t%.10f\t%e\t%e\t%.10f",
                            variant_ids[idx_i].c_str(), variant_ids[idx_j].c_str(),
                            variant_positions[idx_i], variant_positions[idx_j], distance,
                            variant_non_zero_counts[idx_i], variant_non_zero_counts[idx_j],
                            a, b, c, d,
                            OR, CI_lower, CI_upper,
                            p_value, PAdjusted, logP_adj);
                    if (len < 0) len = 0;
                    if ((size_t)len >= sizeof(row)) {   // very long variant IDs
                        vector<char> big((size_t)len + 1);
                        snprintf(big.data(), big.size(), "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%u\t%u\t%u\t%u\t%.10f\t%.10f\t%.10f\t%e\t%e\t%.10f",
                            variant_ids[idx_i].c_str(), variant_ids[idx_j].c_str(),
                            variant_positions[idx_i], variant_positions[idx_j], distance,
                            variant_non_zero_counts[idx_i], variant_non_zero_counts[idx_j],
                            a, b, c, d,
                            OR, CI_lower, CI_upper,
                            p_value, PAdjusted, logP_adj);
                        local_out.append(big.data(), (size_t)len);
                    } else {
                        local_out.append(row, (size_t)len);
                    }
                    if (output_samples) {
                        local_out += '\t'; local_out += samples_v1_str;
                        local_out += '\t'; local_out += samples_v2_str;
                    }
                    local_out += '\n';
                    if (local_out.size() > (1u << 20)) {
                        #pragma omp critical(output)
                        { fwrite(local_out.data(), 1, local_out.size(), output_file); }
                        local_out.clear();
                    }
                }
            }
            #pragma omp critical(output)
            { fwrite(local_out.data(), 1, local_out.size(), output_file); }
            }

        }
        work_done += (uint64_t)(batch_end_i - i) * (uint64_t)ncols;
        print_progress(static_cast<double>(work_done) / work_total);
      }
    }

    print_progress(1.0);
    cout << endl;

    time_t end_time = time(nullptr);
    cout << "\nTotal execution time: " << (end_time - start_time) << " seconds." << endl << endl;

    // Release resources
    fclose(output_file);
    clReleaseMemObject(present_buf);
    clReleaseMemObject(valid_buf);
    clReleaseMemObject(counts_buf);
    clReleaseMemObject(lf_buf);
    clReleaseMemObject(pos_buf);
    clReleaseMemObject(cand_buf);
    clReleaseMemObject(pvals_buf);
    clReleaseMemObject(count_buf);
    clReleaseKernel(kernel);
    clReleaseProgram(program);
    clReleaseCommandQueue(queue);
    clReleaseContext(context);

    return 0;
}
