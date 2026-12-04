// Graph.hpp - contact network as an adjacency list, with a hash map for ID lookup.
#pragma once
#include <algorithm>
#include <queue>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

enum class Status { Healthy, Infected, Recovered, Quarantined, Vaccinated };

inline const char* statusName(Status s) {
    static const char* n[] = {"Healthy", "Infected", "Recovered", "Quarantined", "Vaccinated"};
    return n[static_cast<int>(s)];
}

class Graph {
public:
    // ---- people (hash map: person ID -> internal index, O(1) average) ----
    int addPerson(int id) {
        auto it = index_.find(id);
        if (it != index_.end()) return it->second;
        int i = static_cast<int>(ids_.size());
        index_[id] = i;
        ids_.push_back(id);
        adj_.emplace_back();
        status_.push_back(Status::Healthy);
        return i;
    }
    bool has(int id) const { return index_.count(id) > 0; }
    int indexOf(int id) const {
        auto it = index_.find(id);
        if (it == index_.end()) throw std::out_of_range("No person with ID " + std::to_string(id));
        return it->second;
    }
    int idOf(int i) const { return ids_[i]; }

    // ---- contacts (undirected edges) ----
    bool addContact(int idA, int idB) {
        if (idA == idB) return false;
        int a = addPerson(idA), b = addPerson(idB);
        if (std::find(adj_[a].begin(), adj_[a].end(), b) != adj_[a].end()) return false;
        adj_[a].push_back(b);
        adj_[b].push_back(a);
        ++edges_;
        return true;
    }

    size_t size() const { return ids_.size(); }
    size_t edgeCount() const { return edges_; }
    int degree(int i) const { return static_cast<int>(adj_[i].size()); }
    const std::vector<int>& contacts(int i) const { return adj_[i]; }
    Status status(int i) const { return status_[i]; }
    void setStatus(int i, Status s) { status_[i] = s; }

    void clear() { ids_.clear(); index_.clear(); adj_.clear(); status_.clear(); edges_ = 0; }
    void clearHealth() {  // forget Infected / Recovered, keep protections
        for (auto& s : status_)
            if (s == Status::Infected || s == Status::Recovered) s = Status::Healthy;
    }
    void clearProtection() { for (auto& s : status_) s = Status::Healthy; }
    int count(Status s) const { return static_cast<int>(std::count(status_.begin(), status_.end(), s)); }

    // ---- random community: preferential attachment, so a few hubs appear ----
    void generateRandom(int n, int avgContacts, unsigned seed) {
        clear();
        std::mt19937 rng(seed);
        int m = std::max(1, (avgContacts + 1) / 2);  // each newcomer links to m people -> average degree ~2m
        std::vector<int> bag;                          // each person appears once per contact they have
        for (int i = 0; i < n; ++i) {
            addPerson(i);
            std::set<int> targets;
            int want = std::min(i, m);
            while (static_cast<int>(targets.size()) < want) {
                int j = bag.empty() ? static_cast<int>(rng() % i) : bag[rng() % bag.size()];
                if (j != i) targets.insert(j);
            }
            for (int j : targets) { addContact(i, j); bag.push_back(i); bag.push_back(j); }
        }
    }

    // ---- DFS: connected components (clusters). skipProtected ignores quarantined/vaccinated people ----
    std::vector<std::vector<int>> components(bool skipProtected = false) const {
        std::vector<char> seen(size(), 0);
        std::vector<std::vector<int>> out;
        auto skip = [&](int i) {
            return skipProtected && (status_[i] == Status::Quarantined || status_[i] == Status::Vaccinated);
        };
        for (int s = 0; s < static_cast<int>(size()); ++s) {
            if (seen[s] || skip(s)) continue;
            std::vector<int> comp, stack{s};
            seen[s] = 1;
            while (!stack.empty()) {
                int u = stack.back(); stack.pop_back();
                comp.push_back(u);
                for (int v : adj_[u]) if (!seen[v] && !skip(v)) { seen[v] = 1; stack.push_back(v); }
            }
            out.push_back(std::move(comp));
        }
        return out;
    }

    // ---- depth-limited BFS: everyone within `depth` contact levels of src (src excluded) ----
    std::vector<std::pair<int, int>> trace(int src, int depth) const {
        std::vector<int> level(size(), -1);
        std::queue<int> q;
        level[src] = 0; q.push(src);
        std::vector<std::pair<int, int>> out;
        while (!q.empty()) {
            int u = q.front(); q.pop();
            if (level[u] >= depth) continue;
            for (int v : adj_[u]) if (level[v] < 0) {
                level[v] = level[u] + 1;
                out.emplace_back(v, level[v]);
                q.push(v);
            }
        }
        return out;
    }

    // ---- BFS distances from src (-1 = unreachable) ----
    std::vector<int> distances(int src) const {
        std::vector<int> d(size(), -1);
        std::queue<int> q;
        d[src] = 0; q.push(src);
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (int v : adj_[u]) if (d[v] < 0) { d[v] = d[u] + 1; q.push(v); }
        }
        return d;
    }

    // ---- sorting: everyone ranked by number of contacts (ties -> smaller ID first) ----
    std::vector<int> rankByDegree() const {
        std::vector<int> r(size());
        for (size_t i = 0; i < r.size(); ++i) r[i] = static_cast<int>(i);
        std::sort(r.begin(), r.end(), [&](int a, int b) {
            if (degree(a) != degree(b)) return degree(a) > degree(b);
            return ids_[a] < ids_[b];
        });
        return r;
    }

private:
    std::vector<int> ids_;
    std::unordered_map<int, int> index_;
    std::vector<std::vector<int>> adj_;
    std::vector<Status> status_;
    size_t edges_ = 0;
};
