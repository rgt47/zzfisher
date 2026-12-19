// fisher_exact_standalone.cpp
// Standalone version of Fisher's exact test for r×2 tables
// Compile: g++ -O3 -o fisher_exact fisher_exact_standalone.cpp -lm
// Run:     ./fisher_exact
//
// Or with debug info:
// Compile: g++ -g -O0 -o fisher_exact_debug fisher_exact_standalone.cpp -lm

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <stack>
#include <chrono>
#include <iomanip>

// =============================================================================
// State structure - all mutable state for the algorithm
// =============================================================================
struct FisherState {
    int m;                          // number of rows
    int n;                          // total count
    std::vector<int> r;             // row margins (length m)
    std::vector<int> c;             // column margins (length 2)
    double tol;                     // tolerance for probability comparison
    double log_const;               // log of constant term in probability
    double p_obs;                   // probability of observed table
    std::vector<double> suffix_max; // precomputed suffix products (length m+1)
    double pval;                    // running p-value (starts at 1, subtract)

    double p_max;                   // max probability found
    double p_min;                   // min probability found
    std::vector<int> y_max;         // table achieving max (length m)
    std::vector<int> y_min;         // table achieving min (length m)
    std::vector<int> suffix_r;      // suffix_r[k] = sum(r[k:m-1])
};

// =============================================================================
// compute_prob: Compute probability of a table y
// =============================================================================
double compute_prob(const std::vector<int>& y, const FisherState& state) {
    double log_prob = state.log_const;
    for (int i = 0; i < state.m; i++) {
        log_prob -= std::lgamma(y[i] + 1);
        log_prob -= std::lgamma(state.r[i] - y[i] + 1);
    }
    return std::exp(log_prob);
}

// =============================================================================
// joe_min_recursive: Find minimum probability table
// =============================================================================
void joe_min_recursive(int k, bool descend, std::vector<int> r_avail,
                       int c1, int n_rem, std::vector<int> y,
                       FisherState& state) {
    if (k == state.m) {
        for (int i = 0; i < state.m; i++) {
            if (r_avail[i] >= 0) {
                y[i] = c1;
            }
        }
        double prob = compute_prob(y, state);
        if (prob < state.p_min) {
            state.p_min = prob;
            state.y_min = y;
        }
        return;
    }

    std::vector<int> r_avail_save = r_avail;
    int c1_save = c1;
    int n_rem_save = n_rem;
    std::vector<int> y_save = y;

    int idx = 0;
    int max_r = -1;
    for (int i = 0; i < state.m; i++) {
        if (r_avail[i] > max_r) {
            max_r = r_avail[i];
            idx = i;
        }
    }

    if (descend) {
        y[idx] = std::min(r_avail[idx], c1);
    } else {
        y[idx] = r_avail[idx] - std::min(r_avail[idx], n_rem - c1);
    }

    n_rem = n_rem - r_avail[idx];
    r_avail[idx] = -1;
    c1 = c1 - y[idx];

    joe_min_recursive(k + 1, true, r_avail, c1, n_rem, y, state);

    if (descend) {
        joe_min_recursive(k, false, r_avail_save, c1_save, n_rem_save, y_save, state);
    }
}

// =============================================================================
// find_min: Entry point for minimum probability search
// =============================================================================
void find_min(int c1, std::vector<int> y, int d, FisherState& state) {
    std::vector<int> r_avail(state.m);
    int n_rem = 0;
    for (int i = 0; i < state.m; i++) {
        if (i < d) {
            r_avail[i] = -1;
        } else {
            r_avail[i] = state.r[i];
            n_rem += state.r[i];
        }
    }
    joe_min_recursive(d, true, r_avail, c1, n_rem, y, state);
}

// =============================================================================
// Stack entry for iterative find_max
// =============================================================================
struct FindMaxState {
    int k;
    int c1;
    int n_rem;
    std::vector<int> y;
};

// =============================================================================
// find_max: Find maximum probability table
// =============================================================================
void find_max(int k_start, int c1, int n_rem, std::vector<int> y,
              FisherState& state) {
    std::stack<FindMaxState> stack;
    stack.push({k_start, c1, n_rem, y});

    while (!stack.empty()) {
        FindMaxState curr = stack.top();
        stack.pop();

        int k = curr.k;
        int c1_rem = curr.c1;
        int n_rem_curr = curr.n_rem;
        std::vector<int> y_curr = curr.y;

        if (k >= state.m) {
            double prob = compute_prob(y_curr, state);
            if (prob > state.p_max) {
                state.p_max = prob;
                state.y_max = y_curr;
            }
            continue;
        }

        int d = state.m - k;
        int denom = n_rem_curr + d;
        int y_lo, y_up;

        if (denom == 0 || c1_rem == 0) {
            y_lo = y_up = 0;
        } else {
            y_up = (int)std::floor((double)(state.r[k] + 1) * (c1_rem + d - 1) / denom);
            y_lo = (int)std::ceil((double)(state.r[k] + 1) * (c1_rem + 1) / denom) - 1;
        }
        if (c1_rem == 0) {
            y_lo = y_up = 0;
        }

        int n_after = state.suffix_r[k + 1];
        int feas_lo = std::max(0, c1_rem - n_after);
        int feas_up = std::min(state.r[k], c1_rem);

        y_lo = std::max(y_lo, feas_lo);
        y_up = std::min(y_up, feas_up);

        if (y_lo > y_up) continue;

        for (int y_k = y_lo; y_k <= y_up; y_k++) {
            std::vector<int> y_new = y_curr;
            y_new[k] = y_k;
            stack.push({k + 1, c1_rem - y_k, n_rem_curr - state.r[k], y_new});
        }
    }
}

// =============================================================================
// dhyper_cpp: Hypergeometric probability
// =============================================================================
double dhyper_cpp(int x, int m, int n, int k) {
    if (x < 0 || x > k || x > m || k - x > n) {
        return 0.0;
    }
    double log_prob = 0.0;
    log_prob += std::lgamma(m + 1) - std::lgamma(x + 1) - std::lgamma(m - x + 1);
    log_prob += std::lgamma(n + 1) - std::lgamma(k - x + 1) - std::lgamma(n - k + x + 1);
    log_prob -= std::lgamma(m + n + 1) - std::lgamma(k + 1) - std::lgamma(m + n - k + 1);
    return std::exp(log_prob);
}

// =============================================================================
// traverse: Main traversal for p-value computation
// =============================================================================
void traverse(int k, int c1, std::vector<int> y, double prob_prefix, int n_rem,
              bool descend, int y_k, int dir, int mode, FisherState& state) {

    if (k == state.m - 1) {
        y[state.m - 1] = c1;
        double prob = compute_prob(y, state);
        if (prob > state.p_obs * (1 + state.tol)) {
            state.pval -= prob;
        }
        return;
    }

    int y_lo = std::max(0, c1 - state.suffix_r[k + 1]);
    int y_hi = std::min(state.r[k], c1);

    if (descend) {
        mode = state.y_max[k];
        y_k = mode;
    }

    if (y_k < y_lo) return;
    if (y_k > y_hi) {
        traverse(k, c1, y, prob_prefix, n_rem, false, mode - 1, -1, mode, state);
        return;
    }

    y[k] = y_k;
    double hp = dhyper_cpp(y_k, c1, n_rem - c1, state.r[k]);
    double new_prefix = prob_prefix * hp;
    int new_c1 = c1 - y_k;
    int new_n_rem = state.suffix_r[k + 1];

    auto step_horizontal = [&]() {
        traverse(k, c1, y, prob_prefix, n_rem, false, y_k + dir, dir, mode, state);
    };

    if (state.m - k > 2) {
        if (new_prefix * state.suffix_max[k + 1] <= state.p_obs * (1 + state.tol)) {
            step_horizontal();
            return;
        }

        state.p_max = 0;
        find_max(k + 1, new_c1, new_n_rem, y, state);
        state.p_min = 1;
        find_min(new_c1, y, k + 1, state);

        if (state.p_min > state.p_obs * (1 + state.tol)) {
            state.pval -= new_prefix;
            step_horizontal();
            return;
        }

        if (state.p_max <= state.p_obs * (1 + state.tol)) {
            step_horizontal();
            return;
        }
    }

    traverse(k + 1, new_c1, y, new_prefix, new_n_rem, true, 0, +1, 0, state);
    step_horizontal();
}

// =============================================================================
// choose: Binomial coefficient
// =============================================================================
double choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    return std::exp(std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1));
}

// =============================================================================
// rx2_v3: Main entry point
// =============================================================================
double rx2_v3(const std::vector<std::vector<int>>& dat) {
    FisherState state;
    state.m = dat.size();
    state.tol = 3.45254e-7;
    state.pval = 1.0;

    state.r.resize(state.m);
    state.c.resize(2, 0);
    state.n = 0;

    for (int i = 0; i < state.m; i++) {
        state.r[i] = dat[i][0] + dat[i][1];
        state.n += state.r[i];
        state.c[0] += dat[i][0];
        state.c[1] += dat[i][1];
    }

    std::vector<int> y_obs(state.m);
    if (state.c[0] > state.c[1]) {
        for (int i = 0; i < state.m; i++) {
            y_obs[i] = dat[i][1];
        }
        std::swap(state.c[0], state.c[1]);
    } else {
        for (int i = 0; i < state.m; i++) {
            y_obs[i] = dat[i][0];
        }
    }

    state.suffix_r.resize(state.m + 1);
    state.suffix_r[state.m] = 0;
    for (int i = state.m - 1; i >= 0; i--) {
        state.suffix_r[i] = state.suffix_r[i + 1] + state.r[i];
    }

    state.suffix_max.resize(state.m + 1);
    state.suffix_max[state.m] = 1.0;
    for (int i = state.m - 1; i >= 0; i--) {
        double max_binom = choose(state.r[i], state.r[i] / 2);
        state.suffix_max[i] = state.suffix_max[i + 1] * max_binom;
    }

    state.log_const = 0.0;
    for (int i = 0; i < state.m; i++) {
        state.log_const += std::lgamma(state.r[i] + 1);
    }
    state.log_const += std::lgamma(state.c[0] + 1);
    state.log_const += std::lgamma(state.c[1] + 1);
    state.log_const -= std::lgamma(state.n + 1);

    double log_p_obs = state.log_const;
    for (int i = 0; i < state.m; i++) {
        log_p_obs -= std::lgamma(y_obs[i] + 1);
        log_p_obs -= std::lgamma(state.r[i] - y_obs[i] + 1);
    }
    state.p_obs = std::exp(log_p_obs);

    state.y_max.resize(state.m, 0);
    state.y_min.resize(state.m, 0);
    state.p_max = 0;
    state.p_min = 1;

    find_max(0, state.c[0], state.n, y_obs, state);
    traverse(0, state.c[0], y_obs, 1.0, state.n, true, 0, +1, 0, state);

    return state.pval;
}

// =============================================================================
// print_table: Helper to display a table
// =============================================================================
void print_table(const std::vector<std::vector<int>>& dat) {
    std::cout << "Table (" << dat.size() << " x 2):" << std::endl;
    for (size_t i = 0; i < dat.size(); i++) {
        std::cout << "  [" << dat[i][0] << ", " << dat[i][1] << "]" << std::endl;
    }
}

// =============================================================================
// print_usage: Show command line usage
// =============================================================================
void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " c1_1 c2_1 c1_2 c2_2 [c1_3 c2_3 ...]" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Computes Fisher's exact test p-value for an r×2 table." << std::endl;
    std::cerr << "Arguments are cell values: row1_col1 row1_col2 row2_col1 row2_col2 ..." << std::endl;
    std::cerr << std::endl;
    std::cerr << "Examples:" << std::endl;
    std::cerr << "  " << prog << " 1 2 3 4           # 2x2 table" << std::endl;
    std::cerr << "  " << prog << " 1 2 3 4 5 6       # 3x2 table" << std::endl;
    std::cerr << "  " << prog << " 0 2 1 0 3 1 0 1   # 4x2 table" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Options:" << std::endl;
    std::cerr << "  --test     Run built-in test cases" << std::endl;
    std::cerr << "  --bench    Run benchmark" << std::endl;
    std::cerr << "  --stdin    Read tables from stdin (one per line)" << std::endl;
}

// =============================================================================
// run_tests: Built-in test cases
// =============================================================================
void run_tests() {
    std::cout << "Fisher Exact Test for r×2 Tables (Standalone C++)" << std::endl;
    std::cout << "==================================================" << std::endl << std::endl;

    // Test case 1
    std::vector<std::vector<int>> dat1 = {{0, 2}, {1, 0}, {3, 1}, {0, 1}};
    std::cout << "Test 1:" << std::endl;
    print_table(dat1);
    std::cout << "  p-value: " << std::fixed << std::setprecision(7) << rx2_v3(dat1) << std::endl;
    std::cout << "  Expected: 0.2571429" << std::endl << std::endl;

    // Test case 2
    std::vector<std::vector<int>> dat2 = {{2, 0}, {0, 1}, {1, 2}, {2, 1}};
    std::cout << "Test 2:" << std::endl;
    print_table(dat2);
    std::cout << "  p-value: " << std::fixed << std::setprecision(7) << rx2_v3(dat2) << std::endl;
    std::cout << "  Expected: 0.5714286" << std::endl << std::endl;

    // Test case 3
    std::vector<std::vector<int>> dat3 = {{1, 2}, {3, 4}, {5, 6}};
    std::cout << "Test 3:" << std::endl;
    print_table(dat3);
    std::cout << "  p-value: " << std::fixed << std::setprecision(7) << rx2_v3(dat3) << std::endl;
    std::cout << "  Expected: 1.0000000" << std::endl;
}

// =============================================================================
// run_benchmark: Performance benchmark
// =============================================================================
void run_benchmark() {
    std::cout << "=== BENCHMARK ===" << std::endl;

    std::vector<std::vector<int>> dat1 = {{0, 2}, {1, 0}, {3, 1}, {0, 1}};
    std::vector<std::vector<int>> dat2 = {{2, 0}, {0, 1}, {1, 2}, {2, 1}};

    int n_iter = 1000;
    auto start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < n_iter; i++) {
        rx2_v3(dat1);
        rx2_v3(dat2);
    }
    auto end = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
    double ms_per_call = duration.count() / 1000.0 / (2 * n_iter);

    std::cout << "Iterations: " << 2*n_iter << " calls" << std::endl;
    std::cout << "Total time: " << duration.count() / 1000.0 << " ms" << std::endl;
    std::cout << "Per call:   " << std::fixed << std::setprecision(3) << ms_per_call << " ms" << std::endl;
}

// =============================================================================
// main: Entry point
// =============================================================================
int main(int argc, char* argv[]) {
    // No arguments: show usage
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    // Check for options
    std::string first_arg = argv[1];
    if (first_arg == "--test") {
        run_tests();
        return 0;
    }
    if (first_arg == "--bench") {
        run_benchmark();
        return 0;
    }
    if (first_arg == "--help" || first_arg == "-h") {
        print_usage(argv[0]);
        return 0;
    }

    // Parse table from command line
    // Expect pairs of integers: c1_1 c2_1 c1_2 c2_2 ...
    int n_values = argc - 1;
    if (n_values % 2 != 0) {
        std::cerr << "Error: Need even number of values (pairs for each row)" << std::endl;
        return 1;
    }
    if (n_values < 4) {
        std::cerr << "Error: Need at least 2 rows (4 values)" << std::endl;
        return 1;
    }

    int n_rows = n_values / 2;
    std::vector<std::vector<int>> dat(n_rows, std::vector<int>(2));

    for (int i = 0; i < n_rows; i++) {
        dat[i][0] = std::atoi(argv[1 + 2*i]);
        dat[i][1] = std::atoi(argv[2 + 2*i]);
    }

    // Compute and print result
    double pval = rx2_v3(dat);
    std::cout << std::fixed << std::setprecision(10) << pval << std::endl;

    return 0;
}
