#include "graph.hpp"
#include "run_log.hpp"
#include "dimer_topology_report.hpp"

KPartiteGraph::KPartiteGraph(const std::vector<PrimerOutput>& input, double dimer_min_c,
                             double dimer_max_c, const std::string& export_prefix) {
    Thal::validate_dimer_range(dimer_min_c, dimer_max_c);
    K = input.size() * 2;
    N = 0;
    for (const auto& item : input) {
        N = std::max((long unsigned int)N,
                     std::max(item.left_oligos.size(), item.right_oligos.size()));
    }

    valid_N.resize(K);
    for (index_t k = 0; k < K; ++k) {
        index_t amp = k / 2;
        bool is_left = (k % 2 == 0);
        valid_N[k] = is_left ? input[amp].left_oligos.size() : input[amp].right_oligos.size();
    }

    pair_choices.resize(input.size());
    std::vector<std::vector<double>> binding(input.size());
    for (std::size_t group = 0; group < input.size(); ++group) {
        const auto& output = input[group];
        if (!output.pairs_required) {
            continue;
        }
        bool scored = true;
        for (const auto& pair : output.pairs) {
            const auto left =
                std::find_if(output.left_oligos.begin(), output.left_oligos.end(),
                             [&](const Oligo& o) { return same_oligo(o, pair.left); });
            const auto right =
                std::find_if(output.right_oligos.begin(), output.right_oligos.end(),
                             [&](const Oligo& o) { return same_oligo(o, pair.right); });
            if (left == output.left_oligos.end() || right == output.right_oligos.end()) {
                throw std::invalid_argument("Candidate pair refers to a missing primer");
            }
            pair_choices[group].emplace_back(left - output.left_oligos.begin(),
                                             right - output.right_oligos.begin());
            scored = scored && pair.msa.sequence_count > 0;
            binding[group].push_back(pair.msa.joint_bound_fraction);
        }
        if (pair_choices[group].empty()) {
            throw std::invalid_argument("No valid candidate pair for pool target " +
                                        std::to_string(group));
        }
        if (!scored) {
            binding[group].clear(); // No pair-MSA scores: this group never breaks ties.
        }
    }
    index_pair_binding(binding);

    auto get_oligo = [&](index_t idx) -> const Oligo* {
        index_t k = idx / N;
        index_t n = idx % N;
        if (k % 2 == 0) {
            const auto& v = input[k / 2].left_oligos;
            return n < v.size() ? &v[n] : nullptr;
        } else {
            const auto& v = input[k / 2].right_oligos;
            return n < v.size() ? &v[n] : nullptr;
        }
    };

    // Collect all required edges; the energy cache resolves unchanged ones.
    std::vector<std::pair<index_t, index_t>> edges;
    for (index_t i = 0; i < K * N; i++) {
        for (index_t j = i + 1; j < K * N; j++) {
            if (part(i) != part(j) && get_oligo(i) && get_oligo(j)) {
                edges.emplace_back(i, j);
            }
        }
    }

    // Export only real candidate nodes and exactly the edges we will score.
    // Complete and close the files before launching any dimer calculations.
    if (!export_prefix.empty()) {
        std::ofstream nodes(export_prefix + ".nodes.tsv");
        std::ofstream links(export_prefix + ".edges.tsv");
        std::ofstream meta(export_prefix + ".meta.tsv");
        if (!nodes || !links || !meta) {
            throw std::runtime_error("Cannot open graph export: " + export_prefix);
        }
        nodes << "node_id\tpartition_id\tpool_amplicon_1based\tsegment_id\tside\tcandidate_"
                 "1based\tsequence\tstart\tlength\tpdr_left\tpdr_right\n";
        std::size_t real_nodes = 0;
        for (index_t p = 0; p < K; ++p) {
            const auto& amp = input[p / 2];
            for (index_t n = 0; n < valid_N[p]; ++n) {
                const index_t id = index(p, n);
                const auto& o = *get_oligo(id);
                nodes << id << '\t' << p << '\t' << p / 2 + 1 << '\t' << amp.segment_id << '\t'
                      << (p % 2 ? "R" : "L") << '\t' << n + 1 << '\t' << o.seq << '\t' << o.start
                      << '\t' << o.length << '\t' << amp.pdr_left << '\t' << amp.pdr_right << '\n';
                ++real_nodes;
            }
        }
        links << "source\ttarget\tweight_cal_per_mol\n";
        for (const auto& edge : edges) {
            links << edge.first << '\t' << edge.second << "\tNA\n";
        }
        meta << "key\tvalue\nformat_version\t1\nstatus\tunweighted\n"
             << "partitions\t" << K << "\nnode_id_stride\t" << N << "\nnodes\t" << real_nodes
             << "\nedges\t" << edges.size() << "\ndimer_temp_min_c\t" << dimer_min_c
             << "\ndimer_temp_max_c\t" << dimer_max_c
             << "\nnode_partition_segment_ids\tzero_based\n"
             << "coordinates\tas_stored_in_Oligo_and_PrimerOutput\n"
             << "edges\tundirected_once_no_self_edges_no_within_partition_edges\n";
        std::ofstream allowed(export_prefix + ".allowed_pairs.tsv");
        if (!allowed) {
            throw std::runtime_error("Cannot write allowed pair graph export");
        }
        allowed << "pool_target_index\tleft_node_id\tright_node_id\n";
        for (std::size_t group = 0; group < pair_choices.size(); ++group) {
            for (const auto& pair : pair_choices[group]) {
                allowed << group << '\t' << index(2 * group, pair.first) << '\t'
                        << index(2 * group + 1, pair.second) << '\n';
            }
        }
        meta << "allowed_pairs_file\t" << export_prefix << ".allowed_pairs.tsv\n";
        allowed.close();
        if (!allowed) {
            throw std::runtime_error("Failed writing allowed pair graph export");
        }
        nodes.close();
        links.close();
        meta.close();
        if (!nodes || !links || !meta) {
            throw std::runtime_error("Failed writing graph export: " + export_prefix);
        }
        std::cout << "Exported unweighted K-partite graph before dimer scoring: " << export_prefix
                  << ".{nodes,edges,meta}.tsv (" << real_nodes << " nodes, " << edges.size()
                  << " edges)\n"
                  << std::flush;
    }

    std::size_t total_edges = edges.size();
    const int TW = 14 + 4 + 10 + 6;
    std::cout << "K = " << K << " N = " << N << " nodes = " << K * N << "\n"
              << "required edges = " << total_edges << "\n\n"
              << "Constructing KPartite Graph...\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(14) << "computed" << std::setw(4) << " / " << std::setw(10)
              << "total" << std::setw(6) << "pct"
              << "\n"
              << std::string(TW, '-') << "\n";

    graph = new weight_t*[K * N];
    for (index_t i = 0; i < K * N; i++) {
        graph[i] = new weight_t[K * N];
        for (index_t j = 0; j < K * N; j++) {
            graph[i][j] = (part(i) == part(j)) ? 0 : -1e6;
        }
    }

    vertices = new weight_t[K * N];
    for (index_t i = 0; i < K * N; i++) {
        vertices[i] = 0;
    }

    // Right candidates are stored in reference orientation.
    std::vector<std::string> primer_sequences(K * N);
    for (index_t p = 0; p < K; ++p) {
        for (index_t n = 0; n < valid_N[p]; ++n) {
            const auto id = index(p, n);
            const auto& sequence = get_oligo(id)->seq;
            primer_sequences[id] = p % 2 ? revcomp(sequence) : sequence;
        }
    }

    std::size_t step = 1;
    // Compute only cache misses; concurrent duplicate requests share one result.
    const auto cache_before = Thal::dimer_cache_stats();
    // Self-dimers ride along as (i, i) jobs after the pair edges.
    std::vector<std::pair<index_t, index_t>> jobs = edges;
    for (index_t p = 0; p < K; ++p) {
        for (index_t n = 0; n < valid_N[p]; ++n) {
            jobs.emplace_back(index(p, n), index(p, n));
        }
    }
    total_edges = jobs.size();
    step = std::max((std::size_t)1, total_edges / 20);
    std::vector<weight_t> results(jobs.size());
    std::atomic<std::size_t> count(0);

    std::atomic<bool> failed(false);
    std::exception_ptr worker_error;
    std::mutex error_mutex;
    unsigned int nthreads = std::max(1u, std::thread::hardware_concurrency());
    std::vector<std::thread> threads(nthreads);

    for (unsigned int t = 0; t < nthreads; t++) {
        threads[t] = std::thread([&, t]() {
            try {
                for (std::size_t e = t; e < jobs.size(); e += nthreads) {
                    if (failed.load()) {
                        break;
                    }
                    auto [i, j] = jobs[e];
                    results[e] = Thal::compute_dimer_worst_dg(
                        primer_sequences[i], primer_sequences[j], dimer_min_c, dimer_max_c);
                    std::size_t c = count.fetch_add(1) + 1;
                    if (c % step == 0) {
                        int pct = (int)(100.0 * c / total_edges);
                        // lock for clean cout
                        static std::mutex mtx;
                        std::lock_guard<std::mutex> lock(mtx);
                        std::cout << std::right << std::setw(14) << c << std::setw(4) << " / "
                                  << std::setw(10) << total_edges << std::setw(5) << pct << "%\n";
                    }
                }
            } catch (...) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!worker_error) {
                    worker_error = std::current_exception();
                }
                failed.store(true);
            }
        });
    }
    for (auto& th : threads) {
        th.join();
    }
    if (worker_error) {
        for (index_t i = 0; i < K * N; ++i) {
            delete[] graph[i];
        }
        delete[] graph;
        delete[] vertices;
        std::rethrow_exception(worker_error);
    }
    Thal::flush_dimer_cache();
    const auto cache_after = Thal::dimer_cache_stats();
    const auto reused = cache_after.reused - cache_before.reused;
    std::cout << "Dimer cache: reused " << reused << ", computed " << total_edges - reused << " of "
              << total_edges << " interactions\n";

    // Replace the initial unweighted edge list only after every score exists.
    if (!export_prefix.empty()) {
        std::ofstream links(export_prefix + ".edges.tsv");
        if (!links) {
            throw std::runtime_error("Cannot open weighted graph export: " + export_prefix);
        }
        links << "source\ttarget\tweight_cal_per_mol\n"
              << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (std::size_t e = 0; e < edges.size(); ++e) {
            links << edges[e].first << '\t' << edges[e].second << '\t' << results[e] << '\n';
        }
        links.close();
        if (!links) {
            throw std::runtime_error("Failed writing weighted graph export: " + export_prefix);
        }

        // Preserve the existing metadata, changing only the completion status.
        std::ifstream input_meta(export_prefix + ".meta.tsv");
        if (!input_meta) {
            throw std::runtime_error("Cannot read graph metadata: " + export_prefix);
        }
        std::ostringstream updated;
        std::string line;
        while (std::getline(input_meta, line)) {
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            updated << (line == "status\tunweighted" ? "status\tweighted" : line) << '\n';
        }
        if (input_meta.bad()) {
            throw std::runtime_error("Failed reading graph metadata: " + export_prefix);
        }
        input_meta.close();
        std::ofstream meta(export_prefix + ".meta.tsv");
        meta << updated.str();
        meta.close();
        if (!meta) {
            throw std::runtime_error("Failed updating graph metadata: " + export_prefix);
        }
        std::cout << "Exported calculated dimer weights: " << export_prefix
                  << ".edges.tsv (cal/mol)\n";
    }

    // write results to graph (single threaded, no races)
    for (std::size_t e = 0; e < edges.size(); e++) {
        auto [i, j] = edges[e];
        graph[i][j] = graph[j][i] = results[e];
    }
    self_dg.assign(std::size_t(K) * N, 0);
    for (std::size_t e = edges.size(); e < jobs.size(); ++e) {
        self_dg[jobs[e].first] = results[e];
    }
    // Bound fractions once, so the dimer-load tie-break costs a lookup per edge.
    {
        const std::size_t nodes = std::size_t(K) * N;
        const double conc = Thal::dna_conc_nM();
        pair_fraction.assign(nodes * nodes, 0.0f);
        self_fraction.assign(nodes, 0.0f);
        for (std::size_t e = 0; e < jobs.size(); ++e) {
            const auto [i, j] = jobs[e];
            const auto f =
                static_cast<float>(dimer_bound_fraction(results[e], dimer_min_c, conc, false));
            if (i == j) {
                self_fraction[i] = f;
            } else {
                pair_fraction[std::size_t(i) * nodes + j] = f;
                pair_fraction[std::size_t(j) * nodes + i] = f;
            }
        }
    }
    if (!export_prefix.empty()) {
        std::ofstream selfs(export_prefix + ".self-dimers.tsv");
        selfs << "node_id\tweight_cal_per_mol\n"
              << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (std::size_t e = edges.size(); e < jobs.size(); ++e) {
            selfs << jobs[e].first << '\t' << results[e] << '\n';
        }
        if (!selfs) {
            throw std::runtime_error("Failed writing self-dimer export: " + export_prefix);
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Populated " << count << " edge weights.\n\n";
}

KPartiteGraph::KPartiteGraph(index_t K, index_t N) {
    this->K = K;
    this->N = N;
    graph = new weight_t*[K * N];
    for (index_t i = 0; i < K * N; i++) {
        graph[i] = new weight_t[K * N];
    }
    vertices = new weight_t[K * N];
}

KPartiteGraph::KPartiteGraph(std::string filename) {
    std::ifstream fin(filename);
    index_t E;
    fin >> K >> N >> E;
    graph = new weight_t*[K * N];
    for (index_t i = 0; i < K * N; i++) {
        graph[i] = new weight_t[K * N];
        for (index_t j = 0; j < K * N; j++) {
            graph[i][j] = 0;
        }
    }
    vertices = new weight_t[K * N];
    for (index_t i = 0; i < K * N; i++) {
        vertices[i] = 0;
    }
    index_t dummy;
    for (index_t i = 0; i < K * N; i++) {
        fin >> dummy >> vertices[i];
    }
    for (index_t k = 0; k < E; k++) {
        index_t i, j;
        weight_t w;
        fin >> i >> j >> w;
        graph[i][j] = graph[j][i] = w;
    }
    fin.close();
}

KPartiteGraph::~KPartiteGraph() {
    for (index_t i = 0; i < K * N; i++) {
        delete[] graph[i];
    }
    delete[] graph;
    delete[] vertices;
}

void KPartiteGraph::random_weights() {
    for (index_t i = 0; i < K * N; i++) {
        for (index_t j = i; j < K * N; j++) {
            if (part(i) == part(j)) {
                graph[i][j] = graph[j][i] = 0;
            } else {
                graph[i][j] = graph[j][i] = -random_unit();
            }
        }
    }
    for (index_t i = 0; i < K * N; i++) {
        vertices[i] = -random_unit();
    }
}

void KPartiteGraph::display() {
    for (index_t i = 0; i < K * N; i++) {
        for (index_t j = 0; j < K * N; j++) {
            std::cout << std::setw(10) << graph[i][j];
        }
        std::cout << std::endl;
    }
}

weight_t KPartiteGraph::cost(index_t* solution) {
    weight_t total = 0;
    for (index_t i = 0; i < K; i++) {
        total += vertices[index(i, solution[i])];
        for (index_t j = i + 1; j < K; j++) {
            index_t i_ = index(i, solution[i]), j_ = index(j, solution[j]);
            total += graph[i_][j_];
        }
    }
    return total / K / (K - 1) * 2;
}

weight_t KPartiteGraph::cost(std::vector<index_t> solution) {
    weight_t total = 0;
    for (index_t i = 0; i < K; i++) {
        total += vertices[index(i, solution[i])];
        for (index_t j = i + 1; j < K; j++) {
            index_t i_ = index(i, solution[i]), j_ = index(j, solution[j]);
            total += graph[i_][j_];
        }
    }
    return total / K / (K - 1) * 2;
}

weight_t KPartiteGraph::dfs(index_t k, index_t* solution, std::size_t* count) {
    (*count)++;
    if (k == K) {
        return cost(solution);
    } else {
        weight_t max = -INF;
        for (index_t i = 0; i < N; i++) {
            solution[k] = i;
            weight_t temp = dfs(k + 1, solution, count);
            if (temp > max) {
                max = temp;
            }
        }
        return max;
    }
}

std::vector<index_t> KPartiteGraph::solve_trivial() {
    std::vector<index_t> solution;
    for (index_t i = 0; i < K; i++) {
        solution.push_back(0);
    }
    return solution;
}

std::vector<index_t> KPartiteGraph::solve_fast(std::size_t iter) {
    return random_search_single_fast(iter);
}

weight_t KPartiteGraph::solve(std::size_t iter) {
    index_t* solution = new index_t[K];
    std::size_t count = 0;
    return dfs(0, solution, &count);
}

std::vector<index_t> KPartiteGraph::solve_sa(std::size_t iter) {
    return simulated_annealing(iter);
}

std::vector<index_t> KPartiteGraph::solve_tabu(std::size_t restart, std::size_t iter) {
    return tabu_search(restart, iter);
}

std::vector<index_t> KPartiteGraph::solve_ga(std::size_t pop_size, std::size_t generations,
                                             double mutation_rate) {
    return genetic_algorithm(pop_size, generations, mutation_rate);
}

weight_t KPartiteGraph::random_search(std::size_t iter) {
    index_t* solution = new index_t[K];
    std::size_t i = 0;
    weight_t max = 0;
    while (i < iter) {
        for (index_t k = 0; k < K; k++) {
            solution[k] = random_between(0, N);
        }
        weight_t current = cost(solution);
        while (true) {
            index_t best_k = -1, best_n;
            weight_t best = current;
            for (index_t j = 0; j < K; j++) {
                weight_t next = current;
                for (index_t k = 0; k < K; k++) {
                    if (k == j) {
                        continue;
                    }
                    next -= graph[index(k, solution[k])][index(j, solution[j])];
                }
                for (index_t n = 0; n < N; n++) {
                    weight_t delta = 0;
                    for (index_t k = 0; k < K; k++) {
                        if (k == j) {
                            continue;
                        }
                        delta += graph[index(k, solution[k])][index(j, n)];
                    }
                    weight_t temp = next + delta;
                    if (temp > best + 1e-6) {
                        best = temp;
                        best_k = j;
                        best_n = n;
                    }
                }
            }
            if (best_k == -1) {
                break;
            }
            current = best;
            solution[best_k] = best_n;
        }
        i += 1;
        if (current > max) {
            max = current;
        }
    }
    delete[] solution;
    return max;
}

std::vector<index_t> KPartiteGraph::random_search_single_fast(std::size_t restarts) {
    // solution[p] stores the within-part index n (0..N-1)
    std::vector<index_t> solution(K), best_solution(K);

    // S[p] = sum_{q!=p} w( index(p,solution[p]), index(q,solution[q]) )
    std::vector<weight_t> S(K, 0);

    // contrib[p][n] = sum_{q!=p} w( index(p,n), index(q,solution[q]) )
    std::vector<std::vector<weight_t>> contrib(K, std::vector<weight_t>(N, 0));

    auto gv = [&](int p) -> index_t { return index(p, solution[p]); };
    auto w = [&](index_t u, index_t v) -> weight_t { return graph[u][v]; };
    auto v = [&](index_t u) -> weight_t { return vertices[u]; };

    auto init_S_and_contrib = [&]() {
        // S
        for (int p = 0; p < (int)K; ++p) {
            weight_t s = 0; // v(gv(p)) * 2;
            for (int q = 0; q < (int)K; ++q) {
                if (q != p) {
                    s += w(gv(p), gv(q));
                }
            }
            S[p] = s;
        }
        // contrib
        for (int p = 0; p < (int)K; ++p) {
            for (int n = 0; n < (int)N; ++n) {
                index_t v_ = index(p, n);
                weight_t s = 0; // v(v_) * 2;
                for (int q = 0; q < (int)K; ++q) {
                    if (q != p) {
                        s += w(v_, gv(q));
                    }
                }
                contrib[p][n] = s;
            }
        }
    };

    auto total_from_S = [&]() -> weight_t {
        // each edge counted twice in Σ_p S[p]
        long double sum2 = 0, sum1 = 0;
        for (int p = 0; p < (int)K; ++p) {
            sum2 += (long double)S[p];
        }
        for (int p = 0; p < (int)K; ++p) {
            sum1 += (long double)v(gv(p));
        }
        return (weight_t)(sum2 * 0.5) + sum1;
    };

    weight_t global_best = std::numeric_limits<weight_t>::lowest();

    std::cout << "Random search: " << restarts << " restarts\n"
              << std::string(51, '-') << "\n"
              << std::right << std::setw(10) << "restart" << std::setw(15) << "local_opt"
              << std::setw(15) << "global_best" << std::setw(8) << "moves"
              << "\n"
              << std::string(51, '-') << "\n";

    for (std::size_t r = 0; r < restarts; ++r) {
        for (int p = 0; p < (int)K; ++p) {
            solution[p] = random_between(0, N - 1);
        }

        init_S_and_contrib();
        weight_t current = total_from_S();
        int moves = 0;

        while (true) {
            int best_p = -1, best_n = -1;
            weight_t best_gain = 0;

            for (int p = 0; p < (int)K; ++p) {
                for (int n = 0; n < (int)N; ++n) {
                    if (n == solution[p]) {
                        continue;
                    }
                    weight_t gain = contrib[p][n] - S[p] + v(index(p, n)) - v(gv(p));
                    if (gain > best_gain) {
                        best_gain = gain;
                        best_p = p;
                        best_n = n;
                    }
                }
            }

            if (best_p == -1) {
                break;
            }

            const index_t old_v = gv(best_p);
            solution[best_p] = best_n;
            const index_t new_v = gv(best_p);
            current += best_gain;

            moves++;

            for (int q = 0; q < (int)K; ++q) {
                if (q != best_p) {
                    S[q] += w(new_v, gv(q)) - w(old_v, gv(q));
                }
            }
            S[best_p] = contrib[best_p][best_n];

            for (int q = 0; q < (int)K; ++q) {
                if (q != best_p) {
                    for (int m = 0; m < (int)N; ++m) {
                        const index_t u = index(q, m);
                        contrib[q][m] += w(u, new_v) - w(u, old_v);
                    }
                }
            }

            for (int n = 0; n < (int)N; ++n) {
                const index_t v_ = index(best_p, n);
                weight_t s = 0;
                for (int q = 0; q < (int)K; ++q) {
                    if (q != best_p) {
                        s += w(v_, gv(q));
                    }
                }
                contrib[best_p][n] = s;
            }
        }

        bool improved = current > global_best;
        if (improved) {
            global_best = current;
            best_solution = solution;
        }

        if (improved || r % 1000 == 0) {
            std::cout << std::right << std::fixed << std::setw(10) << r << std::setw(15)
                      << current / K / (K - 1) * 2 << std::setw(15) << global_best / K / (K - 1) * 2
                      << std::setw(8) << moves
                      << (improved ? "  *" : "")
                      // << cost(best_solution) << " "
                      << "\n";
        }
    }

    std::cout << std::string(51, '-') << "\n"
              << "Best solution: " << global_best << "\n";

    return best_solution;
}

std::vector<index_t> KPartiteGraph::simulated_annealing(std::size_t restarts) {
    const std::size_t proposals_per_step = 200;
    const double alpha = 0.985;
    const double Tmin = 1e-6;

    std::vector<index_t> solution(K, 0);
    std::vector<index_t> best_solution(K, 0);
    std::vector<index_t> global_solution(K, 0);

    auto objective = [&]() -> weight_t {
        weight_t obj = 0.0;
        for (index_t p = 0; p < K; ++p) {
            for (index_t q = p + 1; q < K; ++q) {
                obj += graph[index(p, solution[p])][index(q, solution[q])];
            }
        }
        return obj;
    };

    auto gain_of = [&](index_t p, index_t n) -> weight_t {
        weight_t delta = 0.0;
        for (index_t q = 0; q < K; ++q) {
            if (q == p) {
                continue;
            }
            delta += graph[index(p, n)][index(q, solution[q])] -
                     graph[index(p, solution[p])][index(q, solution[q])];
        }
        return delta;
    };

    const int TW = 8 + 16 + 6 + 16 + 14 + 10;
    std::cout << "\nSimulated Annealing  (K=" << K << ", N=" << N << ", restarts=" << restarts
              << ")\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(8) << "Restart" << std::setw(16) << "T0" << std::setw(6)
              << "Steps" << std::setw(16) << "Best(run)" << std::setw(14) << "Global best"
              << std::setw(10) << "Improved"
              << "\n"
              << std::string(TW, '-') << "\n";

    weight_t global_best = std::numeric_limits<weight_t>::lowest();

    for (std::size_t r = 0; r < restarts; ++r) {
        for (index_t p = 0; p < K; ++p) {
            solution[p] = random_between(0, N - 1);
        }
        weight_t current = objective();
        weight_t best_this = current;
        best_solution = solution;

        auto estimate_T0 = [&]() -> double {
            const std::size_t samples = std::min<std::size_t>(1000, (std::size_t)K * N);
            long double s = 0.0L;
            for (std::size_t t = 0; t < samples; ++t) {
                index_t p = random_between(0, K - 1);
                index_t n = solution[p];
                if (N > 1) {
                    do {
                        n = random_between(0, N - 1);
                    } while (n == solution[p]);
                }
                s += std::fabs((long double)gain_of(p, n));
            }
            double avg = samples ? (double)(s / samples) : 1.0;
            return avg > 1e-9 ? avg : 1.0;
        };

        double T = estimate_T0();
        double T0 = T;
        std::size_t steps_done = 0;

        while (T > Tmin) {
            ++steps_done;
            for (std::size_t it = 0; it < proposals_per_step; ++it) {
                index_t p = random_between(0, K - 1);
                index_t n = solution[p];
                if (N > 1) {
                    do {
                        n = random_between(0, N - 1);
                    } while (n == solution[p]);
                }

                weight_t gain = gain_of(p, n);
                bool accept = (gain >= 0.0);
                if (!accept) {
                    accept = (std::exp((double)gain / T) > random_unit());
                }

                if (accept) {
                    solution[p] = n;
                    current += gain;
                    if (current > best_this) {
                        best_this = current;
                        best_solution = solution;
                    }
                }
            }
            T *= alpha;
        }

        bool improved = (best_this > global_best);
        if (improved) {
            global_best = best_this;
            global_solution = best_solution;
        }

        if (improved || (r + 1) % 100 == 0 || r == 0) {
            std::cout << std::right << std::fixed << std::setprecision(4) << std::setw(8) << (r + 1)
                      << std::setw(16) << T0 << std::setw(6) << steps_done << std::setw(16)
                      << best_this / K / (K - 1) * 2 << std::setw(14)
                      << global_best / K / (K - 1) * 2 << std::setw(10) << (improved ? "✓" : "")
                      << "\n";
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Global best: " << global_best << "\n";

    return global_solution;
}

std::vector<index_t> KPartiteGraph::tabu_search(std::size_t restarts, std::size_t iterations) {
    const index_t tabu_tenure = K * 2;

    auto objective = [&](const std::vector<index_t>& sol) -> weight_t {
        weight_t obj = 0.0;
        for (index_t p = 0; p < K; ++p) {
            for (index_t q = p + 1; q < K; ++q) {
                obj += graph[index(p, sol[p])][index(q, sol[q])];
            }
        }
        return obj;
    };

    auto gain_of = [&](const std::vector<index_t>& sol, index_t p, index_t n) -> weight_t {
        weight_t delta = 0.0;
        for (index_t q = 0; q < K; ++q) {
            if (q == p) {
                continue;
            }
            delta +=
                graph[index(p, n)][index(q, sol[q])] - graph[index(p, sol[p])][index(q, sol[q])];
        }
        return delta;
    };

    const int TW = 8 + 12 + 14 + 14 + 14 + 10;
    std::cout << "\nTabu Search  (K=" << K << ", N=" << N << ", restarts=" << restarts
              << ", iterations=" << iterations << ")\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(8) << "Restart" << std::setw(12) << "Init" << std::setw(14)
              << "Iters" << std::setw(14) << "Best(run)" << std::setw(14) << "Global best"
              << std::setw(10) << "Improved"
              << "\n"
              << std::string(TW, '-') << "\n";

    std::vector<index_t> global_best_sol(K, 0);
    weight_t global_best = std::numeric_limits<weight_t>::lowest();

    for (std::size_t r = 0; r < restarts; ++r) {
        std::vector<index_t> solution(K);
        for (index_t p = 0; p < K; ++p) {
            solution[p] = random_between(0, N - 1);
        }

        weight_t current = objective(solution);
        weight_t best_this = current;
        std::vector<index_t> best_sol_this = solution;

        // tabu_list[p][n] = iteration until (p,n) is no longer tabu
        std::vector<std::vector<std::size_t>> tabu_list(K, std::vector<std::size_t>(N, 0));

        for (std::size_t it = 0; it < iterations; ++it) {
            weight_t best_gain = std::numeric_limits<weight_t>::lowest();
            index_t best_p = 0;
            index_t best_n = 0;
            bool found = false;

            for (index_t p = 0; p < K; ++p) {
                for (index_t n = 0; n < N; ++n) {
                    if (n == solution[p]) {
                        continue;
                    }

                    bool is_tabu = (tabu_list[p][n] > it);
                    weight_t gain = gain_of(solution, p, n);
                    bool aspiration = is_tabu && (current + gain > global_best);

                    if (!is_tabu || aspiration) {
                        if (gain > best_gain) {
                            best_gain = gain;
                            best_p = p;
                            best_n = n;
                            found = true;
                        }
                    }
                }
            }

            if (!found) {
                break; // all moves tabu and no aspiration
            }

            tabu_list[best_p][solution[best_p]] = it + tabu_tenure;
            solution[best_p] = best_n;
            current += best_gain;

            if (current > best_this) {
                best_this = current;
                best_sol_this = solution;
            }
        }

        bool improved = (best_this > global_best);
        if (improved) {
            global_best = best_this;
            global_best_sol = best_sol_this;
        }

        if (improved || (r + 1) % 100 == 0 || r == 0) {
            std::cout << std::right << std::fixed << std::setprecision(4) << std::setw(8) << (r + 1)
                      << std::setw(12) << current << std::setw(14) << iterations << std::setw(14)
                      << best_this / K / (K - 1) * 2 << std::setw(14)
                      << global_best / K / (K - 1) * 2 << std::setw(10) << (improved ? "✓" : "")
                      << "\n";
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Global best: " << global_best << "\n";

    return global_best_sol;
}

std::vector<index_t> KPartiteGraph::genetic_algorithm(std::size_t pop_size, std::size_t generations,
                                                      double mutation_rate) {
    using Chromosome = std::vector<index_t>;

    // must take sol as parameter, not capture
    auto objective = [&](const Chromosome& sol) -> weight_t {
        weight_t obj = 0.0;
        for (index_t p = 0; p < K; ++p) {
            for (index_t q = p + 1; q < K; ++q) {
                obj += graph[index(p, sol[p])][index(q, sol[q])];
            }
        }
        return obj;
    };

    auto gain_of = [&](const Chromosome& sol, index_t p, index_t n) -> weight_t {
        weight_t delta = 0.0;
        for (index_t q = 0; q < K; ++q) {
            if (q == p) {
                continue;
            }
            delta +=
                graph[index(p, n)][index(q, sol[q])] - graph[index(p, sol[p])][index(q, sol[q])];
        }
        return delta;
    };

    auto fitness = [&](const Chromosome& c) -> weight_t { return objective(c); };

    auto crossover = [&](const Chromosome& a, const Chromosome& b) -> Chromosome {
        Chromosome child(K);
        for (index_t p = 0; p < K; ++p) {
            child[p] = (random_between(0, 1) ? a[p] : b[p]);
        }
        return child;
    };

    auto mutate = [&](Chromosome c) -> Chromosome {
        for (index_t p = 0; p < K; ++p) {
            if (random_unit() < mutation_rate) {
                c[p] = random_between(0, N - 1);
            }
        }
        return c;
    };

    auto tournament = [&](const std::vector<Chromosome>& pop) -> Chromosome {
        index_t a = random_between(0, (index_t)pop.size() - 1);
        index_t b = random_between(0, (index_t)pop.size() - 1);
        return fitness(pop[a]) > fitness(pop[b]) ? pop[a] : pop[b];
    };

    // init population
    std::vector<Chromosome> pop(pop_size, Chromosome(K));
    for (auto& c : pop) {
        for (index_t p = 0; p < K; ++p) {
            c[p] = random_between(0, N - 1);
        }
    }

    Chromosome best = pop[0];
    weight_t best_obj = fitness(best);

    const int TW = 10 + 14 + 14 + 10;
    std::cout << "\nGenetic Algorithm  (K=" << K << ", N=" << N << ", pop=" << pop_size
              << ", gen=" << generations << ")\n"
              << std::string(TW, '-') << "\n"
              << std::setw(10) << "Gen" << std::setw(14) << "Best(gen)" << std::setw(14)
              << "Global best" << std::setw(10) << "Improved"
              << "\n"
              << std::string(TW, '-') << "\n";

    for (std::size_t g = 0; g < generations; ++g) {
        std::vector<Chromosome> next_pop;
        next_pop.reserve(pop_size);

        // elitism: keep best
        next_pop.push_back(best);

        while (next_pop.size() < pop_size) {
            auto child = crossover(tournament(pop), tournament(pop));
            child = mutate(child);
            next_pop.push_back(child);
        }
        pop = std::move(next_pop);

        // find best in generation
        weight_t gen_best = std::numeric_limits<weight_t>::lowest();
        for (auto& c : pop) {
            weight_t f = fitness(c);
            if (f > gen_best) {
                gen_best = f;
            }
            if (f > best_obj) {
                best_obj = f;
                best = c;
            }
        }

        bool improved = (gen_best > best_obj);
        if (improved || (g + 1) % 500 == 0 || g == 0) {
            std::cout << std::fixed << std::setprecision(4) << std::setw(10) << (g + 1)
                      << std::setw(14) << gen_best / K / (K - 1) * 2 << std::setw(14)
                      << best_obj / K / (K - 1) * 2 << std::setw(10) << (improved ? "✓" : "")
                      << "\n";
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Global best: " << best_obj << "\n";
    return best;
}

std::vector<index_t> KPartiteGraph::solve_bottleneck(std::size_t restarts,
                                                     weight_t& out_threshold) {
    return bottleneck_search(restarts, out_threshold);
}

std::vector<index_t> KPartiteGraph::solve_bottleneck_tabu(std::size_t restarts, std::size_t tenure,
                                                          std::size_t max_iter,
                                                          weight_t& out_threshold) {
    return bottleneck_search_tabu(restarts, tenure, max_iter, out_threshold);
}

weight_t KPartiteGraph::full_bottleneck(const std::vector<index_t>& sol, index_t& bn_p) const {
    weight_t min_w = std::numeric_limits<weight_t>::max();
    for (index_t p = 0; p < K; ++p) {
        assert(sol[p] < valid_N[p]);
        if (const weight_t self = self_weight(p, sol[p]); self < min_w) {
            min_w = self;
            bn_p = p;
        }
        for (index_t q = p + 1; q < K; ++q) {
            assert(sol[q] < valid_N[q]);
            weight_t w = graph[index(p, sol[p])][index(q, sol[q])];
            if (w < min_w) {
                min_w = w;
                bn_p = p;
            }
        }
    }
    return min_w;
}

weight_t KPartiteGraph::evaluate_swap(std::vector<index_t>& sol, index_t p, index_t n) const {
    index_t old_n = sol[p];
    sol[p] = n;
    index_t dummy = 0;
    weight_t val = full_bottleneck(sol, dummy);
    sol[p] = old_n;
    return val;
}

std::vector<index_t> KPartiteGraph::bottleneck_search(std::size_t restarts,
                                                      weight_t& out_threshold) {
    for (index_t p = 0; p < K; ++p) {
        if (valid_N[p] == 0) {
            std::cerr << "bottleneck_search: partition " << p << " has no valid nodes\n";
            out_threshold = std::numeric_limits<weight_t>::lowest();
            return std::vector<index_t>(K, 0);
        }
    }

    std::vector<index_t> best_solution(K, 0);
    out_threshold = std::numeric_limits<weight_t>::lowest();

    const int TW = 10 + 15 + 15 + 8;
    std::cout << "\nBottleneck Search  (K=" << K << ", N=" << N << ", restarts=" << restarts
              << ")\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(10) << "restart" << std::setw(15) << "local_opt"
              << std::setw(15) << "global_best" << std::setw(8) << "moves"
              << "\n"
              << std::string(TW, '-') << "\n";

    for (std::size_t r = 0; r < restarts; ++r) {
        std::vector<index_t> solution(K);
        for (index_t p = 0; p < K; ++p) {
            solution[p] = random_between(0, valid_N[p] - 1);
        }

        index_t bn_p = 0;
        weight_t current = full_bottleneck(solution, bn_p);
        int moves = 0;

        while (true) {
            int best_n = -1;
            weight_t best_val = current;

            for (index_t n = 0; n < valid_N[bn_p]; ++n) {
                if (n == solution[bn_p]) {
                    continue;
                }
                weight_t candidate = evaluate_swap(solution, bn_p, n);
                if (candidate > best_val) {
                    best_val = candidate;
                    best_n = (int)n;
                }
            }

            if (best_n == -1) {
                break;
            }
            solution[bn_p] = best_n;
            current = full_bottleneck(solution, bn_p);
            ++moves;
        }

        bool improved = current > out_threshold;
        if (improved) {
            out_threshold = current;
            best_solution = solution;
        }

        if (improved || r % 10000 == 0) {
            std::cout << std::right << std::fixed << std::setprecision(4) << std::setw(10) << r
                      << std::setw(15) << current << std::setw(15) << out_threshold << std::setw(8)
                      << moves << (improved ? "  *" : "") << "\n";
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Best bottleneck: " << out_threshold << "\n";

    return best_solution;
}

std::vector<index_t> KPartiteGraph::bottleneck_search_tabu(std::size_t restarts, std::size_t tenure,
                                                           std::size_t max_iter,
                                                           weight_t& out_threshold) {
    for (index_t p = 0; p < K; ++p) {
        if (valid_N[p] == 0) {
            std::cerr << "bottleneck_search_tabu: partition " << p << " has no valid nodes\n";
            out_threshold = std::numeric_limits<weight_t>::lowest();
            return std::vector<index_t>(K, 0);
        }
    }

    std::vector<index_t> best_solution(K, 0);
    out_threshold = std::numeric_limits<weight_t>::lowest();

    const int TW = 10 + 15 + 15 + 10 + 8;
    std::cout << "\nTabu Search  (K=" << K << ", N=" << N << ", restarts=" << restarts
              << ", tenure=" << tenure << ", max_iter=" << max_iter << ")\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(10) << "restart" << std::setw(15) << "local_opt"
              << std::setw(15) << "global_best" << std::setw(10) << "iter" << std::setw(8)
              << "moves"
              << "\n"
              << std::string(TW, '-') << "\n";

    for (std::size_t r = 0; r < restarts; ++r) {
        // Fresh tabu list and random solution each restart
        std::vector<std::vector<std::size_t>> tabu(K);
        for (index_t p = 0; p < K; ++p) {
            tabu[p].assign(valid_N[p], 0);
        }

        std::vector<index_t> solution(K);
        for (index_t p = 0; p < K; ++p) {
            solution[p] = random_between(0, valid_N[p] - 1);
        }

        index_t bn_p = 0;
        weight_t current = full_bottleneck(solution, bn_p);

        std::vector<index_t> local_best = solution;
        weight_t local_best_cost = current;
        int moves = 0;

        for (std::size_t iter = 0; iter < max_iter; ++iter) {
            int best_n = -1;
            index_t best_p = 0;
            weight_t best_val = std::numeric_limits<weight_t>::lowest();

            for (index_t p = 0; p < K; ++p) {
                for (index_t n = 0; n < valid_N[p]; ++n) {
                    if (n == solution[p]) {
                        continue;
                    }

                    bool is_tabu = tabu[p][n] > iter;
                    weight_t candidate = evaluate_swap(solution, p, n);

                    // Aspiration: allow tabu move if it beats global best
                    if (is_tabu && candidate <= out_threshold) {
                        continue;
                    }

                    if (candidate > best_val) {
                        best_val = candidate;
                        best_n = (int)n;
                        best_p = p;
                    }
                }
            }

            if (best_n == -1) {
                break;
            }

            tabu[best_p][solution[best_p]] = iter + tenure;
            solution[best_p] = (index_t)best_n;
            current = full_bottleneck(solution, bn_p);
            ++moves;

            if (current > local_best_cost) {
                local_best_cost = current;
                local_best = solution;
            }
        }

        bool improved = local_best_cost > out_threshold;
        if (improved) {
            out_threshold = local_best_cost;
            best_solution = local_best;
        }

        std::cout << std::right << std::fixed << std::setprecision(4) << std::setw(10) << r
                  << std::setw(15) << local_best_cost << std::setw(15) << out_threshold
                  << std::setw(10) << max_iter << std::setw(8) << moves << (improved ? "  *" : "")
                  << "\n";
    }

    std::cout << std::string(TW, '-') << "\n"
              << "Best bottleneck: " << out_threshold << "\n";

    return best_solution;
}

void KPartiteGraph::index_pair_binding(const std::vector<std::vector<double>>& binding) {
    if (binding.size() != pair_choices.size()) {
        throw std::invalid_argument("Pair binding must cover every pair group");
    }
    std::vector<std::unordered_map<std::uint64_t, double>> maps(binding.size());
    for (std::size_t group = 0; group < binding.size(); ++group) {
        if (binding[group].empty()) {
            continue;
        }
        if (binding[group].size() != pair_choices[group].size()) {
            throw std::invalid_argument("Pair binding must parallel the allowed pairs");
        }
        for (std::size_t i = 0; i < binding[group].size(); ++i) {
            const double value = binding[group][i];
            if (!std::isfinite(value) || value < 0 || value > 1) {
                throw std::invalid_argument("Pair binding must be finite and in [0,1]");
            }
            const auto& choice = pair_choices[group][i];
            maps[group][pair_key(choice.first, choice.second)] = value;
        }
    }
    pair_binding = std::move(maps);
}

void KPartiteGraph::set_pair_choices(
    const std::vector<std::vector<std::pair<index_t, index_t>>>& choices,
    const std::vector<std::vector<double>>& binding) {
    if (choices.size() * 2 != K) {
        throw std::invalid_argument("Pair choices need one group per amplicon");
    }
    for (std::size_t group = 0; group < choices.size(); ++group) {
        for (const auto& choice : choices[group]) {
            const index_t left_n = valid_N.empty() ? N : valid_N[2 * group];
            const index_t right_n = valid_N.empty() ? N : valid_N[2 * group + 1];
            if (choice.first >= left_n || choice.second >= right_n) {
                throw std::invalid_argument("Pair choice refers to a missing candidate");
            }
        }
    }
    auto previous = pair_choices;
    pair_choices = choices;
    try {
        index_pair_binding(binding);
    } catch (...) {
        pair_choices = std::move(previous); // Leave the graph unchanged on bad input.
        throw;
    }
}

std::array<double, 2>
KPartiteGraph::panel_pair_binding(const std::vector<index_t>& solution) const {
    double lowest = 1, total = 0;
    std::size_t scored = 0;
    for (std::size_t group = 0; group < pair_binding.size(); ++group) {
        if (pair_binding[group].empty() || 2 * group + 1 >= solution.size()) {
            continue;
        }
        const auto found =
            pair_binding[group].find(pair_key(solution[2 * group], solution[2 * group + 1]));
        // Selections always come from pair_choices; an unlisted pair scores as unbound.
        const double value = found == pair_binding[group].end() ? 0.0 : found->second;
        lowest = std::min(lowest, value);
        total += value;
        ++scored;
    }
    if (!scored) {
        return {0, 0};
    }
    return {lowest, total / scored};
}

void KPartiteGraph::validate_pair_choices(const std::vector<index_t>& solution) const {
    for (std::size_t group = 0; group < pair_choices.size(); ++group) {
        const auto& choices = pair_choices[group];
        if (!choices.empty() &&
            std::find(choices.begin(), choices.end(),
                      std::make_pair(solution[2 * group], solution[2 * group + 1])) ==
                choices.end()) {
            throw std::invalid_argument("Solution contains an unvalidated primer pair");
        }
    }
}

void KPartiteGraph::set_search_seeds(const std::vector<std::vector<index_t>>& seeds) {
    for (const auto& solution : seeds) {
        if (solution.size() != K) {
            throw std::invalid_argument("Seed panel size must equal K");
        }
        for (index_t p = 0; p < K; ++p) {
            if (solution[p] >= (valid_N.empty() ? N : valid_N[p])) {
                throw std::invalid_argument("Seed panel candidate out of range");
            }
        }
        validate_pair_choices(solution);
    }
    search_seeds = seeds;
}

void KPartiteGraph::enable_landscape(const std::vector<double>& cutoffs) {
    adaptive_landscape = false;
    landscape_points.clear();
    for (double cutoff : cutoffs) {
        if (!std::isfinite(cutoff)) {
            throw std::invalid_argument("Landscape cutoff must be finite");
        }
        landscape_points.push_back({cutoff, {}, {}});
    }
}

void KPartiteGraph::enable_adaptive_landscape(double min_cutoff, double max_cutoff) {
    if (!std::isfinite(min_cutoff) || !std::isfinite(max_cutoff) || min_cutoff >= max_cutoff) {
        throw std::invalid_argument("Adaptive landscape requires finite min < max");
    }
    adaptive_landscape = true;
    landscape_min = min_cutoff;
    landscape_max = max_cutoff;
    landscape_bounds.assign(K, -std::numeric_limits<double>::infinity());
    landscape_bound_panels.assign(K, {});
}

void KPartiteGraph::finalize_landscape() {
    if (!adaptive_landscape) {
        return;
    }
    std::vector<double> cutoffs{landscape_min, landscape_max};
    for (const auto& point : landscape_points) {
        cutoffs.push_back(point.cutoff);
    }
    for (double bound : landscape_bounds) {
        if (bound >= landscape_min && bound <= landscape_max) {
            cutoffs.push_back(bound);
            const double above = std::nextafter(bound, std::numeric_limits<double>::infinity());
            if (above <= landscape_max) {
                cutoffs.push_back(above);
            }
        }
    }
    std::sort(cutoffs.begin(), cutoffs.end());
    cutoffs.erase(std::unique(cutoffs.begin(), cutoffs.end()), cutoffs.end());
    std::vector<std::vector<index_t>> panels;
    for (const auto& panel : landscape_bound_panels) {
        if (!panel.empty() && std::find(panels.begin(), panels.end(), panel) == panels.end()) {
            panels.push_back(panel);
        }
    }
    landscape_points.clear();
    for (double cutoff : cutoffs) {
        DimerLandscapePoint point{cutoff, {}, {}};
        for (const auto& panel : panels) {
            const auto metrics = dimer_cutoff_metrics(panel, cutoff);
            if (point.solution.empty() ||
                metrics.affected_primers < point.metrics.affected_primers) {
                point.solution = panel;
                point.metrics = metrics;
            }
        }
        landscape_points.push_back(std::move(point));
    }
}

void KPartiteGraph::observe_panel(const std::vector<index_t>& solution) {
    if (adaptive_landscape) {
        auto minima = selected_primer_worst_dg(solution);
        std::sort(minima.begin(), minima.end());
        for (std::size_t k = 0; k < minima.size(); ++k) {
            if (minima[k] > landscape_bounds[k]) {
                landscape_bounds[k] = minima[k];
                landscape_bound_panels[k] = solution;
            }
        }
        return; // Ranked witnesses recover the exact observed count envelope at export.
    }
    for (auto& point : landscape_points) {
        const auto metrics = dimer_cutoff_metrics(solution, point.cutoff);
        if (point.solution.empty() || metrics.affected_primers < point.metrics.affected_primers) {
            point.solution = solution;
            point.metrics = metrics;
        }
    }
}

void KPartiteGraph::optimize_landscape(std::size_t points, double min_cutoff, double max_cutoff,
                                       bool adaptive, std::size_t restarts, std::size_t iterations,
                                       unsigned seed, double selection_cutoff) {
    if (points < 2 || !restarts || !iterations || !std::isfinite(min_cutoff) ||
        !std::isfinite(max_cutoff) || min_cutoff >= max_cutoff ||
        !std::isfinite(max_cutoff - min_cutoff)) {
        throw std::invalid_argument("Invalid optimized landscape settings");
    }
    auto panels = search_seeds;
    enable_landscape({}); // Extra searches are distinct from passive observation.
    std::vector<DimerLandscapePoint> optimized_points;
    auto refresh = [&]() {
        for (auto& point : optimized_points) {
            for (const auto& panel : panels) {
                const auto m = dimer_cutoff_metrics(panel, point.cutoff);
                if (m.affected_primers < point.metrics.affected_primers) {
                    point.solution = panel;
                    point.metrics = m;
                }
            }
        }
    };
    for (std::size_t run = 0; run < points; ++run) {
        double cutoff;
        std::string reason;
        if (!adaptive) {
            cutoff = min_cutoff + (max_cutoff - min_cutoff) * run / (points - 1);
            reason = "evenly spaced cutoff grid";
        } else if (run == 0) {
            cutoff = min_cutoff;
            reason = "lower range endpoint";
        } else if (run == 1) {
            cutoff = max_cutoff;
            reason = "upper range endpoint";
        } else if (run == 2 && selection_cutoff > min_cutoff && selection_cutoff < max_cutoff) {
            cutoff = selection_cutoff;
            reason = "configured panel-selection cutoff";
        } else {
            double priority = -1;
            bool found = false;
            for (std::size_t i = 1; i < optimized_points.size(); ++i) {
                const auto& left = optimized_points[i - 1];
                const auto& right = optimized_points[i];
                const double mid = left.cutoff + (right.cutoff - left.cutoff) / 2;
                if (mid <= left.cutoff || mid >= right.cutoff) {
                    continue;
                }
                // Concentrate searches where count changes and the interval is wide.
                const double score =
                    (right.cutoff - left.cutoff) *
                    (1.0 + right.metrics.affected_primers - left.metrics.affected_primers);
                if (score > priority) {
                    priority = score;
                    cutoff = mid;
                    found = true;
                    std::ostringstream why;
                    why << std::setprecision(10) << "midpoint of [" << left.cutoff << ", "
                        << right.cutoff << "]; best-known endpoint affected counts "
                        << left.metrics.affected_primers << " -> " << right.metrics.affected_primers
                        << "; priority = " << right.cutoff - left.cutoff << " * (1 + "
                        << right.metrics.affected_primers - left.metrics.affected_primers
                        << ") = " << score << " (largest remaining interval priority)";
                    reason = why.str();
                }
            }
            if (!found) {
                break; // No representable interior cutoff remains.
            }
        }
        set_search_seeds(panels);
        const unsigned run_seed = seed + static_cast<unsigned>(run);
        seed_random(run_seed);
        RunLogBlock cutoff_block("Cutoff " + std::to_string(cutoff) + " cal/mol");
        std::ostringstream progress;
        progress << std::setprecision(10) << "\nLandscape search " << run + 1 << "/" << points
                 << ": cutoff = " << cutoff << " cal/mol; seed = " << run_seed
                 << "\n  Next cutoff reason: " << reason << "\n  Budget: " << restarts
                 << " restarts x " << iterations << " proposals\n";
        std::cout << progress.str();
        weight_t objective;
        const auto begin = std::chrono::steady_clock::now();
        const double cooling = std::exp(std::log(1e-6) / iterations);
        auto solution =
            solve_affected_primers_sa(restarts, iterations, 1, cooling, cutoff, objective);
        const long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                            std::chrono::steady_clock::now() - begin)
                            .count();
        const auto metrics = dimer_cutoff_metrics(solution, cutoff);
        std::ostringstream result;
        result << std::setprecision(10) << "Landscape result: cutoff = " << cutoff
               << " cal/mol; affected primers = " << metrics.affected_primers << "/" << K << " ("
               << std::fixed << std::setprecision(1) << 100.0 * metrics.affected_primers / K
               << "%); search time = " << ms << " ms\n";
        std::cout << result.str();
        cutoff_block.complete(std::to_string(metrics.affected_primers) + "/" + std::to_string(K) +
                              " affected primers");
        optimized_points.push_back(
            {cutoff, solution, metrics, metrics.affected_primers, run_seed, ms});
        if (std::find(panels.begin(), panels.end(), solution) == panels.end()) {
            panels.push_back(solution);
        }
        refresh();
        std::sort(optimized_points.begin(), optimized_points.end(),
                  [](const auto& a, const auto& b) { return a.cutoff < b.cutoff; });
    }
    set_search_seeds({});
    landscape_points = std::move(optimized_points);
}

weight_t KPartiteGraph::rank_bottleneck_score(const std::vector<index_t>& solution,
                                              std::size_t allowed_bad) const {
    const std::size_t edge_count = K < 2 ? 0 : std::size_t(K) * (K - 1) / 2;
    if (edge_count == 0 || allowed_bad >= edge_count) {
        throw std::invalid_argument("rank bottleneck requires K >= 2 and allowed_bad < K*(K-1)/2");
    }
    if (solution.size() != K) {
        throw std::invalid_argument("rank bottleneck solution size must equal K");
    }
    for (index_t p = 0; p < K; ++p) {
        const index_t count = valid_N.empty() ? N : valid_N[p];
        if (solution[p] >= count) {
            throw std::invalid_argument("rank bottleneck solution contains an invalid candidate");
        }
    }
    validate_pair_choices(solution);
    std::vector<weight_t> edges;
    edges.reserve(edge_count + K);
    for (index_t p = 0; p < K; ++p) {
        if (!self_dg.empty()) {
            edges.push_back(self_weight(p, solution[p]));
        }
        for (index_t q = p + 1; q < K; ++q) {
            const weight_t w = graph[index(p, solution[p])][index(q, solution[q])];
            if (!std::isfinite(w)) {
                throw std::invalid_argument("rank bottleneck requires finite edge weights");
            }
            edges.push_back(w);
        }
    }
    // Zero-based rank k is the (k+1)-th smallest value; no full sort needed.
    std::nth_element(edges.begin(), edges.begin() + allowed_bad, edges.end());
    return edges[allowed_bad];
}

weight_t KPartiteGraph::dimer_sum_score(const std::vector<index_t>& solution) const {
    if (K < 2 || solution.size() != K) {
        throw std::invalid_argument("dimer sum requires K >= 2 and a solution of size K");
    }
    for (index_t p = 0; p < K; ++p) {
        if (solution[p] >= (valid_N.empty() ? N : valid_N[p])) {
            throw std::invalid_argument("dimer sum contains an invalid candidate");
        }
    }
    validate_pair_choices(solution);
    weight_t total = 0;
    for (index_t p = 0; p < K; ++p) {
        if (!self_dg.empty()) {
            total += self_weight(p, solution[p]);
        }
        for (index_t q = p + 1; q < K; ++q) {
            const weight_t w = graph[index(p, solution[p])][index(q, solution[q])];
            if (!std::isfinite(w)) {
                throw std::invalid_argument("Non-finite dimer edge");
            }
            total += w;
        }
    }
    if (!std::isfinite(total)) {
        throw std::invalid_argument("Non-finite dimer sum");
    }
    return total;
}

double KPartiteGraph::dimer_load(const std::vector<index_t>& solution) const {
    if (pair_fraction.empty() || solution.size() != K) {
        return 0;
    }
    const std::size_t nodes = std::size_t(K) * N;
    double load = 0;
    for (index_t p = 0; p < K; ++p) {
        const std::size_t a = index(p, solution[p]);
        load += self_fraction[a];
        const float* row = pair_fraction.data() + a * nodes;
        for (index_t q = p + 1; q < K; ++q) {
            load += row[index(q, solution[q])];
        }
    }
    return load;
}

std::size_t KPartiteGraph::count_below_cutoff(const std::vector<index_t>& solution,
                                              weight_t cutoff) const {
    std::size_t count = 0;
    for (index_t p = 0; p < K; ++p) {
        count += self_weight(p, solution[p]) < cutoff;
        for (index_t q = p + 1; q < K; ++q) {
            count += graph[index(p, solution[p])][index(q, solution[q])] < cutoff;
        }
    }
    return count;
}

std::vector<index_t> KPartiteGraph::solve_cutoff_sa(std::size_t restarts, std::size_t max_iter,
                                                    double init_temp, double cooling,
                                                    weight_t cutoff, weight_t& out_score) {
    if (!std::isfinite(cutoff)) {
        throw std::invalid_argument("dimer cutoff must be finite");
    }
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, 0, out_score, false, cutoff);
}

DimerCutoffMetrics KPartiteGraph::dimer_cutoff_metrics(const std::vector<index_t>& solution,
                                                       weight_t cutoff) const {
    if (K < 2 || K % 2 != 0 || solution.size() != K || !std::isfinite(cutoff)) {
        throw std::invalid_argument("Dimer amplicon metrics require an even K and a finite cutoff");
    }
    for (index_t p = 0; p < K; ++p) {
        if (solution[p] >= (valid_N.empty() ? N : valid_N[p])) {
            throw std::invalid_argument("Dimer amplicon metrics contain an invalid candidate");
        }
    }
    DimerCutoffMetrics metrics;
    std::vector<bool> affected(K, false);
    for (index_t p = 0; p < K; ++p) {
        if (const auto self = self_weight(p, solution[p]); self < cutoff) {
            ++metrics.below_cutoff;
            affected[p] = true;
            metrics.severity += cutoff - self;
        }
        for (index_t q = p + 1; q < K; ++q) {
            const auto dg = graph[index(p, solution[p])][index(q, solution[q])];
            if (!std::isfinite(dg)) {
                throw std::invalid_argument("Non-finite dimer edge");
            }
            if (dg >= cutoff) {
                continue;
            }
            ++metrics.below_cutoff;
            affected[p] = affected[q] = true;
            metrics.severity += cutoff - dg;
        }
    }
    metrics.affected_primers = std::count(affected.begin(), affected.end(), true);
    for (index_t p = 0; p < K; p += 2) {
        metrics.affected_amplicons += affected[p] || affected[p + 1];
    }
    if (!std::isfinite(metrics.severity)) {
        throw std::invalid_argument("Non-finite dimer severity");
    }
    return metrics;
}

std::vector<index_t> KPartiteGraph::solve_affected_amplicons_sa(std::size_t restarts,
                                                                std::size_t max_iter,
                                                                double init_temp, double cooling,
                                                                weight_t cutoff,
                                                                weight_t& out_score) {
    if (K % 2 != 0 || !std::isfinite(cutoff)) {
        throw std::invalid_argument(
            "Affected amplicon search requires an even K and a finite cutoff");
    }
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, 0, out_score, false, cutoff,
                              CutoffObjective::Amplicons);
}

std::vector<index_t> KPartiteGraph::solve_affected_primers_sa(std::size_t restarts,
                                                              std::size_t max_iter,
                                                              double init_temp, double cooling,
                                                              weight_t cutoff,
                                                              weight_t& out_score) {
    if (K % 2 != 0 || !std::isfinite(cutoff)) {
        throw std::invalid_argument(
            "Affected primer search requires an even K and a finite cutoff");
    }
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, 0, out_score, false, cutoff,
                              CutoffObjective::Primers);
}

std::vector<weight_t>
KPartiteGraph::selected_primer_worst_dg(const std::vector<index_t>& solution) const {
    if (K < 2 || solution.size() != K) {
        throw std::invalid_argument("Primer dimer minima require K >= 2 and a solution of size K");
    }
    for (index_t p = 0; p < K; ++p) {
        if (solution[p] >= (valid_N.empty() ? N : valid_N[p])) {
            throw std::invalid_argument("Primer dimer minima contain an invalid candidate");
        }
    }
    std::vector<weight_t> minima(K, std::numeric_limits<weight_t>::max());
    for (index_t p = 0; p < K; ++p) {
        minima[p] = std::min(minima[p], self_weight(p, solution[p]));
        for (index_t q = p + 1; q < K; ++q) {
            const auto dg = graph[index(p, solution[p])][index(q, solution[q])];
            if (!std::isfinite(dg)) {
                throw std::invalid_argument("Non-finite primer dimer edge");
            }
            minima[p] = std::min(minima[p], dg);
            minima[q] = std::min(minima[q], dg);
        }
    }
    return minima;
}

weight_t KPartiteGraph::primer_fraction_bound_score(const std::vector<index_t>& solution,
                                                    std::size_t allowed_primers) const {
    if (allowed_primers >= K) {
        throw std::invalid_argument("Primer allowance must be smaller than K");
    }
    auto minima = selected_primer_worst_dg(solution);
    // A primer is affected at c iff its minimum incident dG is strictly < c.
    // Therefore minima[k] is the largest cutoff allowing at most k primers,
    // including repeated minima when both endpoints share the worst edge.
    std::nth_element(minima.begin(), minima.begin() + allowed_primers, minima.end());
    return minima[allowed_primers];
}

std::vector<index_t> KPartiteGraph::solve_primer_fraction_bound_sa(std::size_t restarts,
                                                                   std::size_t max_iter,
                                                                   double init_temp, double cooling,
                                                                   std::size_t allowed_primers,
                                                                   weight_t& out_bound) {
    if (K % 2 != 0 || allowed_primers >= K) {
        throw std::invalid_argument(
            "Primer fraction-bound search requires an even K and allowance < K");
    }
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, allowed_primers, out_bound,
                              false, std::nullopt, CutoffObjective::PrimerBound);
}

std::vector<index_t> KPartiteGraph::solve_sum_sa(std::size_t restarts, std::size_t max_iter,
                                                 double init_temp, double cooling,
                                                 weight_t& out_score) {
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, 0, out_score, true);
}

std::vector<index_t> KPartiteGraph::solve_rank_bottleneck_sa(std::size_t restarts,
                                                             std::size_t max_iter, double init_temp,
                                                             double cooling,
                                                             std::size_t allowed_bad,
                                                             weight_t& out_threshold) {
    return solve_objective_sa(restarts, max_iter, init_temp, cooling, allowed_bad, out_threshold,
                              false);
}

std::vector<index_t> KPartiteGraph::solve_objective_sa(std::size_t restarts, std::size_t max_iter,
                                                       double init_temp, double cooling,
                                                       std::size_t allowed_bad,
                                                       weight_t& out_threshold, bool sum,
                                                       std::optional<weight_t> cutoff,
                                                       CutoffObjective cutoff_objective) {
    const std::size_t edge_count = K < 2 ? 0 : std::size_t(K) * (K - 1) / 2;
    const auto allowance_limit =
        cutoff_objective == CutoffObjective::PrimerBound ? std::size_t(K) : edge_count;
    if (edge_count == 0 || allowed_bad >= allowance_limit) {
        throw std::invalid_argument(
            "SA objective requires K >= 2 and allowance below its objective limit");
    }
    if (restarts == 0 || !std::isfinite(init_temp) || init_temp <= 0 || !std::isfinite(cooling) ||
        cooling <= 0 || cooling > 1) {
        throw std::invalid_argument("invalid rank bottleneck SA parameters");
    }
    // Non-primer constructors represent rectangular graphs with N candidates.
    if (valid_N.empty()) {
        valid_N.assign(K, N);
    }
    for (index_t p = 0; p < K; ++p) {
        if (valid_N[p] == 0) {
            throw std::invalid_argument("rank bottleneck partition has no valid candidates");
        }
    }
    return bottleneck_search_sa(restarts, max_iter, init_temp, cooling, out_threshold, allowed_bad,
                                sum, cutoff, cutoff_objective);
}

std::vector<index_t> KPartiteGraph::bottleneck_search_sa(std::size_t restarts, std::size_t max_iter,
                                                         double init_temp, double cooling,
                                                         weight_t& out_threshold,
                                                         std::size_t allowed_bad, bool sum,
                                                         std::optional<weight_t> cutoff,
                                                         CutoffObjective cutoff_objective) {
    // Priority 0 counts selected pairs forbidden by the hard 3' rules (edge weight
    // kForbiddenDimerDg), so a panel with fewer forbidden pairs always wins,
    // whatever the objective. It is always 0 when no rule is set.
    using Objective = std::array<weight_t, 5>;
    bool any_forbidden = false;
    for (index_t p = 0; p < K && !any_forbidden; ++p) {
        for (index_t a = 0; a < valid_N[p] && !any_forbidden; ++a) {
            any_forbidden = self_weight(p, a) <= kForbiddenDimerDg / 2;
        }
    }
    for (index_t p = 0; p < K && !any_forbidden; ++p) {
        for (index_t q = p + 1; q < K && !any_forbidden; ++q) {
            for (index_t a = 0; a < valid_N[p] && !any_forbidden; ++a) {
                for (index_t b = 0; b < valid_N[q]; ++b) {
                    if (graph[index(p, a)][index(q, b)] <= kForbiddenDimerDg / 2) {
                        any_forbidden = true;
                        break;
                    }
                }
            }
        }
    }
    auto forbidden_pairs = [&](const std::vector<index_t>& solution) -> weight_t {
        if (!any_forbidden) {
            return 0;
        }
        std::size_t count = 0;
        for (index_t p = 0; p < K; ++p) {
            count += self_weight(p, solution[p]) <= kForbiddenDimerDg / 2;
            for (index_t q = p + 1; q < K; ++q) {
                count += graph[index(p, solution[p])][index(q, solution[q])] <=
                         kForbiddenDimerDg / 2;
            }
        }
        return static_cast<weight_t>(count);
    };
    auto base_score = [&](const std::vector<index_t>& solution) -> std::array<weight_t, 4> {
        if (cutoff_objective == CutoffObjective::PrimerBound) {
            return {primer_fraction_bound_score(solution, allowed_bad), 0, 0, 0};
        }
        if (cutoff_objective != CutoffObjective::Pairs) {
            const auto metrics = dimer_cutoff_metrics(solution, *cutoff);
            if (cutoff_objective == CutoffObjective::Primers) {
                // Lexicographic: affected count; then the dimer-load band (coarse, so
                // binding still decides within a band); then the weakest, then average,
                // selected pair's template binding.
                const auto binding = panel_pair_binding(solution);
                return {-static_cast<weight_t>(metrics.affected_primers),
                        -dimer_load_band(dimer_load(solution)), binding[0], binding[1]};
            }
            return {-static_cast<weight_t>(metrics.affected_amplicons), -metrics.severity, 0, 0};
        }
        if (cutoff) {
            return {-static_cast<weight_t>(count_below_cutoff(solution, *cutoff)), 0, 0, 0};
        }
        if (sum) {
            return {dimer_sum_score(solution), 0, 0, 0};
        }
        if (allowed_bad > 0) {
            return {rank_bottleneck_score(solution, allowed_bad), 0, 0, 0};
        }
        index_t ignored = 0;
        return {full_bottleneck(solution, ignored), 0, 0, 0};
    };
    auto score = [&](const std::vector<index_t>& solution) -> Objective {
        const auto base = base_score(solution);
        return {-forbidden_pairs(solution), base[0], base[1], base[2], base[3]};
    };
    for (index_t p = 0; p < K; ++p) {
        if (valid_N[p] == 0) {
            std::cerr << "bottleneck_search_sa: partition " << p << " has no valid nodes\n";
            out_threshold = std::numeric_limits<weight_t>::lowest();
            return std::vector<index_t>(K, 0);
        }
    }

    std::vector<index_t> best_solution(K, 0);
    out_threshold = std::numeric_limits<weight_t>::lowest();
    Objective best_cost{out_threshold, out_threshold, out_threshold, out_threshold,
                        out_threshold};
    for (const auto& seed : search_seeds) {
        const auto value = score(seed);
        observe_panel(seed);
        if (value > best_cost) {
            best_cost = value;
            best_solution = seed;
            out_threshold = value[1];
        }
    }

    const int TW = 10 + 15 + 15 + 10 + 12;
    std::cout << "\nSA Search  (K=" << K << ", N=" << N << ", objective="
              << (cutoff_objective == CutoffObjective::PrimerBound ? "primer-fraction-bound"
                  : cutoff_objective == CutoffObjective::Primers   ? "min-affected-primers"
                  : cutoff_objective == CutoffObjective::Amplicons ? "min-affected-amplicons"
                  : cutoff                                         ? "min-below-cutoff"
                  : sum                                            ? "sum"
                                                                   : "rank")
              << (cutoff_objective == CutoffObjective::PrimerBound ? ", allowed_primers="
                                                                   : ", allowed_bad=")
              << allowed_bad << (cutoff ? ", cutoff_cal_per_mol=" : "");
    if (cutoff) {
        std::cout << *cutoff;
    }
    std::cout << ", restarts=" << restarts << ", max_iter=" << max_iter
              << ", init_temp=" << init_temp << ", cooling=" << cooling << ")\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(10) << "restart" << std::setw(15) << "local_opt"
              << std::setw(15) << "global_best" << std::setw(10) << "iter" << std::setw(12)
              << "final_temp"
              << "\n"
              << std::string(TW, '-') << "\n";

    for (std::size_t r = 0; r < restarts; ++r) {
        std::vector<index_t> solution(K);
        if (r < search_seeds.size()) {
            solution = search_seeds[r];
        } else {
            for (index_t p = 0; p < K; ++p) {
                solution[p] = random_between(0, valid_N[p] - 1);
            }

            for (std::size_t group = 0; group < pair_choices.size(); ++group) {
                if (!pair_choices[group].empty()) {
                    const auto choice =
                        pair_choices[group][random_between(0, pair_choices[group].size() - 1)];
                    solution[2 * group] = choice.first;
                    solution[2 * group + 1] = choice.second;
                }
            }
        }
        observe_panel(solution);
        Objective current = score(solution);

        std::vector<index_t> local_best = solution;
        Objective local_best_cost = current;

        double temp = init_temp;

        std::size_t iter = 0;
        for (; iter < max_iter; ++iter) {
            // Pick random partition and random candidate node
            index_t p = random_between(0, K - 1);
            index_t n = random_between(0, valid_N[p] - 1);
            index_t other = p;
            index_t other_n = solution[p];
            if (p / 2 < pair_choices.size() && !pair_choices[p / 2].empty()) {
                const auto& choices = pair_choices[p / 2];
                const auto choice = choices[random_between(0, choices.size() - 1)];
                p = (p / 2) * 2;
                other = p + 1;
                n = choice.first;
                other_n = choice.second;
            }
            if (n == solution[p] && (other == p || other_n == solution[other])) {
                continue;
            }

            const index_t old_n = solution[p], old_other = solution[other];
            solution[p] = n;
            if (other != p) {
                solution[other] = other_n;
            }
            Objective candidate = score(solution);
            solution[p] = old_n;
            if (other != p) {
                solution[other] = old_other;
            }
            // Use the first changed priority for annealing acceptance.
            // Counts use integer units; severity differences use kcal/mol.
            double delta = 0;
            for (std::size_t priority = 0; priority < candidate.size(); ++priority) {
                if (candidate[priority] == current[priority]) {
                    continue;
                }
                delta = candidate[priority] - current[priority];
                // Priority 0: forbidden-pair count. Primers: priority 2 is the integer
                // dimer-load band; binding tie-breaks (3-4) are fractions in [0,1].
                if (cutoff_objective == CutoffObjective::Amplicons && priority == 2) {
                    delta /= 1000.0;
                }
                break;
            }

            // Accept if better, or with probability exp(delta/temp) if worse
            bool accept = candidate > current || random_unit() < std::exp(delta / temp);

            if (accept) {
                solution[p] = n;
                if (other != p) {
                    solution[other] = other_n;
                }
                current = candidate;

                if (current > local_best_cost) {
                    local_best_cost = current;
                    local_best = solution;
                    observe_panel(solution);
                } else if (adaptive_landscape) {
                    observe_panel(solution);
                }
            }

            temp *= cooling;
            if (temp < 1e-6) {
                break; // frozen
            }
        }

        bool improved = local_best_cost > best_cost;
        if (improved) {
            best_cost = local_best_cost;
            out_threshold = best_cost[1];
            best_solution = local_best;
        }
        if (improved || r % 100 == 0) {
            std::cout << std::right << std::fixed << std::setprecision(4) << std::setw(10) << r
                      << std::setw(15) << local_best_cost[1] << std::setw(15) << out_threshold
                      << std::setw(10) << iter << std::setw(12) << std::scientific
                      << std::setprecision(2) << temp << (improved ? "  *" : "") << "\n";
        }
    }

    std::cout << std::string(TW, '-') << "\n"
              << (cutoff_objective == CutoffObjective::PrimerBound ? "Best primer bound: "
                  : cutoff_objective != CutoffObjective::Pairs     ? "Best affected objective: "
                                                                   : "Best bottleneck: ")
              << std::fixed << std::setprecision(4) << out_threshold << "\n";
    if (any_forbidden) {
        std::cout << "Forbidden 3' pairs (incl. self) in best panel: " << -best_cost[0]
                  << (best_cost[0] < 0 ? " (no rule-compliant alternative found)" : "") << "\n";
    }
    if (cutoff_objective != CutoffObjective::Pairs) {
        const auto metrics = dimer_cutoff_metrics(
            best_solution,
            cutoff_objective == CutoffObjective::PrimerBound ? out_threshold : *cutoff);
        std::cout << "Affected primers: " << metrics.affected_primers << " / " << K
                  << "; affected amplicons: " << metrics.affected_amplicons << " / " << K / 2
                  << "; severity: " << metrics.severity << " cal/mol\n";
        if (cutoff_objective == CutoffObjective::Primers &&
            std::any_of(pair_binding.begin(), pair_binding.end(),
                        [](const auto& group) { return !group.empty(); })) {
            const auto binding = panel_pair_binding(best_solution);
            std::cout << "Template binding of selected pairs (tie-break): min " << binding[0]
                      << ", mean " << binding[1] << "\n";
        }
        if (cutoff_objective == CutoffObjective::Primers && !pair_fraction.empty()) {
            const double load = dimer_load(best_solution);
            std::cout << "Dimer load (sum of bound fractions; tie-break in "
                      << kDimerLoadBandDecades << "-decade bands): " << std::scientific
                      << std::setprecision(3) << load << std::fixed << " (band "
                      << dimer_load_band(load) << ")\n";
        }
    }

    return best_solution;
}
