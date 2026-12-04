// Simulator.hpp - BFS spread simulation, intervention strategies, Monte Carlo comparison.
#pragma once
#include <functional>
#include <limits>
#include "Graph.hpp"

struct Outcome {
    int total = 0;                          // everyone ever infected (incl. patient zero)
    int days = 0;                           // number of days the outbreak lasted
    int peakDay = 0;                        // day with most new cases (day 0 excluded)
    std::vector<std::vector<int>> waves;    // waves[d] = people (indices) newly infected on day d
    std::vector<Status> finalState;
    std::vector<int> daily() const {
        std::vector<int> d;
        for (const auto& w : waves) d.push_back(static_cast<int>(w.size()));
        return d;
    }
};

struct Stats { double avgTotal = 0, avgDays = 0, avgPeak = 0; int minTotal = 0, maxTotal = 0; };
using BaseMaker = std::function<std::vector<Status>(std::mt19937&)>;

class Simulator {
public:
    // p = chance a contact is infected; efficacy = how well a vaccine blocks infection (1 = fully)
    Simulator(const Graph& g, double p, double efficacy, unsigned seed)
        : g_(g), p_(p), eff_(efficacy), rng_(seed) {}

    // Protections currently on the graph (Quarantined / Vaccinated); everyone else Healthy.
    std::vector<Status> currentBase() const {
        std::vector<Status> b(g_.size(), Status::Healthy);
        for (size_t i = 0; i < b.size(); ++i) {
            Status s = g_.status(static_cast<int>(i));
            if (s == Status::Quarantined || s == Status::Vaccinated) b[i] = s;
        }
        return b;
    }

    // One outbreak. Level-by-level BFS with a queue: each level is one day.
    Outcome run(int zero, std::vector<Status> state) {
        Outcome o;
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::queue<int> q;
        state[zero] = Status::Infected;
        q.push(zero);
        o.total = 1;
        o.waves.push_back({zero});
        while (!q.empty()) {
            size_t level = q.size();
            std::vector<int> wave;
            while (level--) {
                int u = q.front(); q.pop();
                for (int v : g_.contacts(u)) {
                    double pr;
                    if (state[v] == Status::Healthy) pr = p_;
                    else if (state[v] == Status::Vaccinated) pr = p_ * (1.0 - eff_);
                    else continue;  // infected, recovered or quarantined: cannot be infected
                    if (U(rng_) < pr) { state[v] = Status::Infected; q.push(v); wave.push_back(v); }
                }
                state[u] = Status::Recovered;
            }
            if (wave.empty()) break;
            o.total += static_cast<int>(wave.size());
            o.waves.push_back(std::move(wave));
        }
        o.days = static_cast<int>(o.waves.size()) - 1;
        size_t best = 0;
        for (size_t d = 1; d < o.waves.size(); ++d)
            if (o.waves[d].size() > best) { best = o.waves[d].size(); o.peakDay = static_cast<int>(d); }
        o.finalState = std::move(state);
        return o;
    }

    // Many outbreaks; the maker builds the starting protections (may be random each run).
    Stats monteCarlo(int zero, int runs, const BaseMaker& make) {
        Stats s; s.minTotal = std::numeric_limits<int>::max();
        for (int r = 0; r < runs; ++r) {
            Outcome o = run(zero, make(rng_));
            s.avgTotal += o.total; s.avgDays += o.days; s.avgPeak += o.peakDay;
            s.minTotal = std::min(s.minTotal, o.total); s.maxTotal = std::max(s.maxTotal, o.total);
        }
        s.avgTotal /= runs; s.avgDays /= runs; s.avgPeak /= runs;
        return s;
    }

    std::mt19937& rng() { return rng_; }

private:
    const Graph& g_;
    double p_, eff_;
    std::mt19937 rng_;
};

// ---------------- who to protect ----------------
inline bool candidate(const std::vector<Status>& base, int i, int exclude) {
    return i != exclude && base[i] == Status::Healthy;
}

inline std::vector<int> pickTopDegree(const Graph& g, int k, int exclude, const std::vector<Status>& base) {
    std::vector<int> out;
    for (int i : g.rankByDegree()) {
        if (static_cast<int>(out.size()) >= k) break;
        if (candidate(base, i, exclude)) out.push_back(i);
    }
    return out;
}

inline std::vector<int> pickRandom(const Graph& g, int k, int exclude, const std::vector<Status>& base, std::mt19937& rng) {
    std::vector<int> pool;
    for (int i = 0; i < static_cast<int>(g.size()); ++i) if (candidate(base, i, exclude)) pool.push_back(i);
    std::shuffle(pool.begin(), pool.end(), rng);
    if (static_cast<int>(pool.size()) > k) pool.resize(k);
    return pool;
}

// Priority queue of risk = contacts / (1 + distance from patient zero): well-connected AND close to the source.
inline std::vector<int> pickByRisk(const Graph& g, int k, int zero, const std::vector<Status>& base) {
    std::vector<int> dist = g.distances(zero);
    std::priority_queue<std::pair<double, int>> pq;
    for (int i = 0; i < static_cast<int>(g.size()); ++i)
        if (candidate(base, i, zero)) {
            // People in other clusters (dist == -1) get risk 0: they are picked last, so we still return k when possible.
            double risk = dist[i] > 0 ? g.degree(i) / (1.0 + dist[i]) : 0.0;
            pq.push({risk, -g.idOf(i)});
        }
    std::vector<int> out;
    while (!pq.empty() && static_cast<int>(out.size()) < k) {
        out.push_back(g.indexOf(-pq.top().second));
        pq.pop();
    }
    return out;
}

struct StrategyResult { std::string name; Stats stats; };

inline std::vector<StrategyResult> compareStrategies(Simulator& sim, const Graph& g, int zero, int k, int runs) {
    std::vector<Status> base = sim.currentBase();
    auto with = [](std::vector<Status> b, const std::vector<int>& who, Status s) {
        for (int i : who) b[i] = s;
        return b;
    };
    const auto top = pickTopDegree(g, k, zero, base);
    const auto risk = pickByRisk(g, k, zero, base);
    std::string K = std::to_string(k);
    std::vector<StrategyResult> r;
    r.push_back({"No new intervention", sim.monteCarlo(zero, runs, [&](std::mt19937&) { return base; })});
    r.push_back({"Quarantine " + K + " random people", sim.monteCarlo(zero, runs, [&](std::mt19937& g2) {
        return with(base, pickRandom(g, k, zero, base, g2), Status::Quarantined); })});
    r.push_back({"Quarantine top " + K + " hubs", sim.monteCarlo(zero, runs, [&](std::mt19937&) {
        return with(base, top, Status::Quarantined); })});
    r.push_back({"Vaccinate top " + K + " hubs", sim.monteCarlo(zero, runs, [&](std::mt19937&) {
        return with(base, top, Status::Vaccinated); })});
    r.push_back({"Vaccinate " + K + " by risk priority", sim.monteCarlo(zero, runs, [&](std::mt19937&) {
        return with(base, risk, Status::Vaccinated); })});
    return r;
}
