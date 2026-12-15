#include "dimer_cache.hpp"

int main(int argc, char** argv) {
    assert(argc == 2);
    const std::string directory = std::string(argv[1]) + "-cache-" +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    fs::create_directories(directory);
    std::atomic<int> calls(0);
    auto calculate = [&] { ++calls; return -1234.56789012345; };
    {
        DimerInteractionCache cache("callback-failure", "");
        bool rejected = false;
        try {
            cache.get("A", "B", 1, 2, []() -> double {
                throw std::runtime_error("callback failed");
            });
        } catch (const std::runtime_error&) { rejected = true; }
        assert(rejected);
        assert(cache.get("A", "B", 1, 2, [] { return 7.; }) == 7.);
        assert(cache.stats().computed == 1);
    }
    {
        DimerInteractionCache cache("conditions-A", directory);
        // Duplicate concurrent edges must share one in-flight calculation.
        std::vector<std::future<double>> requests;
        for (int i = 0; i < 16; ++i)
            requests.push_back(std::async(std::launch::async, [&] {
                return cache.get("ACGT", "TGCA", 58, 62, calculate);
            }));
        for (auto& result : requests) assert(result.get() == -1234.56789012345);
        assert(calls == 1 && cache.stats().computed == 1 && cache.stats().reused == 15);
        cache.flush();
    }
    {
        DimerInteractionCache cache("conditions-A", directory);
        assert(cache.get("ACGT", "TGCA", 58, 62, calculate) == -1234.56789012345);
        assert(calls == 1); // Persistent reuse, exact round trip.
        cache.get("ACGT", "AAAA", 58, 62, calculate); // New candidate.
        cache.get("ACGT", "TGCA", 59, 62, calculate); // Changed range.
        cache.get("TGCA", "ACGT", 58, 62, calculate); // Preserve ordered scoring.
        assert(calls == 4);
        cache.flush();
    }
    {
        DimerInteractionCache cache("conditions-B", directory);
        cache.get("ACGT", "TGCA", 58, 62, calculate);
        assert(calls == 5); // Changed salts/parameter context cannot reuse A.
        cache.flush();
    }
    // Two writers initialized from the same snapshot publish disjoint batches.
    {
        DimerInteractionCache a("conditions-A", directory), b("conditions-A", directory);
        a.get("CCCC", "AAAA", 58, 62, calculate);
        b.get("GGGG", "AAAA", 58, 62, calculate);
        auto flush_a = std::async(std::launch::async, [&] { a.flush(); });
        auto flush_b = std::async(std::launch::async, [&] { b.flush(); });
        flush_a.get(); flush_b.get();
        DimerInteractionCache loaded("conditions-A", directory);
        const auto before = calls.load();
        loaded.get("CCCC", "AAAA", 58, 62, calculate);
        loaded.get("GGGG", "AAAA", 58, 62, calculate);
        assert(calls == before);
    }
    // Unpublished partial batches are ignored; damaged published batches fail.
    fs::create_directories(fs::path(directory) / ".pending-test");
    std::ofstream(fs::path(directory) / ".pending-test" / "entries") << "partial";
    DimerInteractionCache valid("conditions-A", directory);
    for (const auto& namespace_dir : fs::directory_iterator(directory)) {
        if (!namespace_dir.is_directory()) continue;
        for (const auto& shard : fs::directory_iterator(namespace_dir)) {
            if (shard.path().extension() != ".tsv") continue;
            std::ofstream(shard.path(), std::ios::app) << "damage";
        }
    }
    bool rejected = false;
    try { DimerInteractionCache corrupt("conditions-A", directory); }
    catch (const std::runtime_error&) { rejected = true; }
    assert(rejected);
    std::cout << "PASS: concurrent and persistent reuse, new candidates, invalidation, atomic batches and corruption checks\n";
}
