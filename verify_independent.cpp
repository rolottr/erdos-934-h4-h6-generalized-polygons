// Independent portable C++17 verifier for Erdos Problem #934
// Constructs W(q) (q in {2,3,4,5,7}) and H(q) (q in {2,3,4}) from scratch,
// applies same-line anti-flag apex surgery, verifies simplicity, max degree,
// exact all-pairs edge-endpoint distance via explicit shortest-path BFS,
// and confirms far-flag negative controls fail with endpoint distance > m-1.

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <string>
#include <vector>

using namespace std;

struct GF {
    int q;
    vector<vector<int>> add, sub, mul;
    vector<int> inv;

    explicit GF(int q_) : q(q_), add(q_, vector<int>(q_)), sub(q_, vector<int>(q_)),
                          mul(q_, vector<int>(q_)), inv(q_, 0) {
        if (q == 4) {
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    add[a][b] = sub[a][b] = a ^ b;
                    int r = 0;
                    for (int i = 0; i < 2; ++i)
                        if ((b >> i) & 1) r ^= (a << i);
                    if (r & 4) r ^= 7;
                    mul[a][b] = r;
                }
            }
            inv = {0, 1, 3, 2};
        } else {
            for (int a = 0; a < q; ++a) {
                for (int b = 0; b < q; ++b) {
                    add[a][b] = (a + b) % q;
                    sub[a][b] = (a - b + q) % q;
                    mul[a][b] = (a * b) % q;
                }
                if (a > 0) {
                    for (int b = 1; b < q; ++b)
                        if ((a * b) % q == 1) inv[a] = b;
                }
            }
        }
    }
};

struct Incidence {
    int P, L;
    vector<vector<int>> lines;
    vector<vector<int>> pt_lines;
    vector<pair<int, int>> base_edges;
};

Incidence build_wq(int q) {
    GF F(q);
    vector<array<int, 4>> pts;
    map<array<int, 4>, int> idx;
    for (int a = 0; a < q; ++a)
      for (int b = 0; b < q; ++b)
        for (int c = 0; c < q; ++c)
          for (int d = 0; d < q; ++d) {
              array<int, 4> v = {a, b, c, d};
              int first = 0;
              for (int x : v) if (x != 0) { first = x; break; }
              if (first == 1) {
                  idx[v] = (int)pts.size();
                  pts.push_back(v);
              }
          }
    int P = (int)pts.size();
    set<vector<int>> lset;
    for (int i = 0; i < P; ++i) {
        const auto& u = pts[i];
        for (int j = i + 1; j < P; ++j) {
            const auto& v = pts[j];
            int s = F.add[F.sub[F.mul[u[0]][v[1]]][F.mul[u[1]][v[0]]]]
                         [F.sub[F.mul[u[2]][v[3]]][F.mul[u[3]][v[2]]]];
            if (s != 0) continue;
            vector<int> lp = {i, j};
            for (int c = 1; c < q; ++c) {
                array<int, 4> w;
                for (int k = 0; k < 4; ++k) w[k] = F.add[u[k]][F.mul[c][v[k]]];
                int first = 0;
                for (int x : w) if (x != 0) { first = x; break; }
                int iv = F.inv[first];
                for (int k = 0; k < 4; ++k) w[k] = F.mul[iv][w[k]];
                lp.push_back(idx[w]);
            }
            sort(lp.begin(), lp.end());
            lset.insert(lp);
        }
    }
    Incidence inc;
    inc.P = P;
    inc.lines.assign(lset.begin(), lset.end());
    inc.L = (int)inc.lines.size();
    inc.pt_lines.resize(P);
    for (int li = 0; li < inc.L; ++li) {
        for (int p : inc.lines[li]) {
            inc.pt_lines[p].push_back(li);
            inc.base_edges.push_back({p, P + li});
        }
    }
    return inc;
}

Incidence build_hq(int q) {
    GF F(q);
    vector<array<int, 7>> pts;
    map<array<int, 7>, int> idx;
    int total = 1;
    for (int k = 0; k < 7; ++k) total *= q;
    for (int mask = 1; mask < total; ++mask) {
        array<int, 7> v;
        int tmp = mask;
        for (int k = 6; k >= 0; --k) { v[k] = tmp % q; tmp /= q; }
        int first = 0;
        for (int x : v) if (x != 0) { first = x; break; }
        if (first != 1) continue;
        int quad = F.add[F.add[F.mul[v[0]][v[4]]][F.mul[v[1]][v[5]]]][F.mul[v[2]][v[6]]];
        if (F.sub[quad][F.mul[v[3]][v[3]]] == 0) {
            idx[v] = (int)pts.size();
            pts.push_back(v);
        }
    }
    int P = (int)pts.size();
    int two = F.add[1][1];
    auto pl = [&](const array<int, 7>& u, const array<int, 7>& v, int i, int j) {
        return F.sub[F.mul[u[i]][v[j]]][F.mul[u[j]][v[i]]];
    };
    set<vector<int>> lset;
    for (int i = 0; i < P; ++i) {
        const auto& u = pts[i];
        for (int j = i + 1; j < P; ++j) {
            const auto& v = pts[j];
            int b = F.add[F.add[F.mul[u[0]][v[4]]][F.mul[u[4]][v[0]]]]
                         [F.add[F.add[F.mul[u[1]][v[5]]][F.mul[u[5]][v[1]]]]
                               [F.add[F.mul[u[2]][v[6]]][F.mul[u[6]][v[2]]]]];
            b = F.sub[b][F.mul[two][F.mul[u[3]][v[3]]]];
            if (b != 0) continue;
            if (pl(u, v, 1, 2) != pl(u, v, 3, 4)) continue;
            if (pl(u, v, 5, 6) != pl(u, v, 0, 3)) continue;
            if (pl(u, v, 4, 5) != pl(u, v, 2, 3)) continue;
            if (pl(u, v, 0, 1) != pl(u, v, 3, 6)) continue;
            if (F.add[pl(u, v, 0, 2)][pl(u, v, 3, 5)] != 0) continue;
            if (F.add[pl(u, v, 4, 6)][pl(u, v, 1, 3)] != 0) continue;
            vector<int> lp = {i, j};
            for (int c = 1; c < q; ++c) {
                array<int, 7> w;
                for (int k = 0; k < 7; ++k) w[k] = F.add[u[k]][F.mul[c][v[k]]];
                int first = 0;
                for (int x : w) if (x != 0) { first = x; break; }
                int iv = F.inv[first];
                for (int k = 0; k < 7; ++k) w[k] = F.mul[iv][w[k]];
                lp.push_back(idx[w]);
            }
            sort(lp.begin(), lp.end());
            lset.insert(lp);
        }
    }
    Incidence inc;
    inc.P = P;
    inc.lines.assign(lset.begin(), lset.end());
    inc.L = (int)inc.lines.size();
    inc.pt_lines.resize(P);
    for (int li = 0; li < inc.L; ++li) {
        for (int p : inc.lines[li]) {
            inc.pt_lines[p].push_back(li);
            inc.base_edges.push_back({p, P + li});
        }
    }
    return inc;
}

struct VerifyOut {
    int max_deg;
    int max_ep_dist;
};

VerifyOut check_graph(int n, const vector<pair<int, int>>& edges) {
    set<pair<int, int>> seen;
    vector<vector<int>> adj(n);
    for (auto [u, v] : edges) {
        assert(u != v && u >= 0 && u < n && v >= 0 && v < n);
        auto e = u < v ? make_pair(u, v) : make_pair(v, u);
        assert(!seen.count(e));
        seen.insert(e);
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    int max_deg = 0;
    for (int i = 0; i < n; ++i) max_deg = max(max_deg, (int)adj[i].size());

    vector<vector<int>> dist(n, vector<int>(n, 1000000));
    vector<int> q(n);
    for (int s = 0; s < n; ++s) {
        int h = 0, t = 0;
        dist[s][s] = 0;
        q[t++] = s;
        while (h < t) {
            int u = q[h++];
            int du = dist[s][u] + 1;
            for (int v : adj[u]) {
                if (dist[s][v] > du) {
                    dist[s][v] = du;
                    q[t++] = v;
                }
            }
        }
    }
    int worst = 0;
    int m = (int)edges.size();
    for (int i = 0; i < m; ++i) {
        int u1 = edges[i].first, v1 = edges[i].second;
        const auto& du1 = dist[u1];
        const auto& dv1 = dist[v1];
        for (int j = i + 1; j < m; ++j) {
            int u2 = edges[j].first, v2 = edges[j].second;
            int d = min({du1[u2], du1[v2], dv1[u2], dv1[v2]});
            if (d > worst) worst = d;
        }
    }
    return {max_deg, worst};
}

vector<pair<int, int>> same_line_apex(const Incidence& inc, int k) {
    set<pair<int, int>> del;
    vector<int> nbrs;
    for (int i = 0; i < k; ++i) {
        int p = inc.lines[0][i];
        int Li = -1;
        for (int l : inc.pt_lines[p]) if (l != 0) { Li = l; break; }
        assert(Li >= 0);
        del.insert({p, inc.P + Li});
        nbrs.push_back(p);
        nbrs.push_back(inc.P + Li);
    }
    vector<pair<int, int>> edges;
    for (auto e : inc.base_edges) if (!del.count(e)) edges.push_back(e);
    int X = inc.P + inc.L;
    for (int u : nbrs) edges.push_back({X, u});
    return edges;
}

vector<pair<int, int>> far_flags_apex(const Incidence& inc, int k, int target_dist) {
    int N = inc.P + inc.L;
    vector<vector<int>> adj(N);
    for (auto [u, v] : inc.base_edges) { adj[u].push_back(v); adj[v].push_back(u); }
    auto bfs = [&](int src) {
        vector<int> d(N, 99);
        queue<int> qq; d[src] = 0; qq.push(src);
        while (!qq.empty()) {
            int u = qq.front(); qq.pop();
            for (int v : adj[u]) if (d[v] > d[u] + 1) { d[v] = d[u] + 1; qq.push(v); }
        }
        return d;
    };
    vector<int> cp, cl;
    for (int p = 0; p < inc.P && (int)cp.size() < k; ++p) {
        auto dp = bfs(p);
        bool ok = true;
        for (int x : cp) if (dp[x] < target_dist) ok = false;
        if (!ok) continue;
        for (int l : inc.pt_lines[p]) {
            auto dl = bfs(inc.P + l);
            bool lok = true;
            for (int y : cl) if (dl[inc.P + y] < target_dist) lok = false;
            if (lok) { cp.push_back(p); cl.push_back(l); break; }
        }
    }
    assert((int)cp.size() == k);
    set<pair<int, int>> del;
    for (int i = 0; i < k; ++i) del.insert({cp[i], inc.P + cl[i]});
    vector<pair<int, int>> edges;
    for (auto e : inc.base_edges) if (!del.count(e)) edges.push_back(e);
    int X = N;
    for (int i = 0; i < k; ++i) {
        edges.push_back({X, cp[i]});
        edges.push_back({X, inc.P + cl[i]});
    }
    return edges;
}

int main() {
    auto t_all = chrono::steady_clock::now();
    cout << "=== Independent C++17 Verification: t = 4 (W(q)) ===" << endl;
    for (int q : {2, 3, 4, 5, 7}) {
        int Delta = q + 1, k = Delta / 2;
        auto inc = build_wq(q);
        assert(inc.P == (q + 1) * (q * q + 1) && inc.L == inc.P);
        auto g = same_line_apex(inc, k);
        long long exp_m = 1LL * Delta * Delta * Delta * Delta - 2LL * Delta * Delta * Delta + 2LL * Delta * Delta + k;
        assert((long long)g.size() == exp_m);
        auto r = check_graph(inc.P + inc.L + 1, g);
        assert(r.max_deg == Delta && r.max_ep_dist == 3);
        cout << "  PASS W(" << q << ") Delta=" << Delta << " k=" << k
             << " |V|=" << inc.P + inc.L + 1 << " |E|=" << g.size()
             << " max_deg=" << r.max_deg << " max_ep_dist=" << r.max_ep_dist
             << " => h_4(" << Delta << ") >= " << (long long)g.size() + 1 << endl;
        if (k >= 2) {
            auto gf = far_flags_apex(inc, k, 4);
            auto rf = check_graph(inc.P + inc.L + 1, gf);
            assert(rf.max_ep_dist > 3);
            cout << "    PASS NEG-CTRL far_flags W(" << q << "): max_ep_dist=" << rf.max_ep_dist << " > 3" << endl;
        }
    }

    cout << "\n=== Independent C++17 Verification: t = 6 (H(q)) ===" << endl;
    for (int q : {2, 3, 4}) {
        int Delta = q + 1, k = Delta / 2;
        auto inc = build_hq(q);
        long long exp_p = 1LL * (q + 1) * (1LL * q * q * q * q + 1LL * q * q + 1);
        assert(inc.P == exp_p && inc.L == exp_p);
        auto g = same_line_apex(inc, k);
        long long d2 = 1LL * Delta * Delta;
        long long d3 = d2 * Delta, d4 = d3 * Delta, d5 = d4 * Delta, d6 = d5 * Delta;
        long long exp_m = d6 - 4 * d5 + 7 * d4 - 6 * d3 + 3 * d2 + k;
        assert((long long)g.size() == exp_m);
        auto r = check_graph(inc.P + inc.L + 1, g);
        assert(r.max_deg == Delta && r.max_ep_dist == 5);
        cout << "  PASS H(" << q << ") Delta=" << Delta << " k=" << k
             << " |V|=" << inc.P + inc.L + 1 << " |E|=" << g.size()
             << " max_deg=" << r.max_deg << " max_ep_dist=" << r.max_ep_dist
             << " => h_6(" << Delta << ") >= " << (long long)g.size() + 1 << endl;
        if (k >= 2) {
            auto gf = far_flags_apex(inc, k, 6);
            auto rf = check_graph(inc.P + inc.L + 1, gf);
            assert(rf.max_ep_dist > 5);
            cout << "    PASS NEG-CTRL far_flags H(" << q << "): max_ep_dist=" << rf.max_ep_dist << " > 5" << endl;
        }
    }
    double ms = chrono::duration<double, milli>(chrono::steady_clock::now() - t_all).count();
    cout << "\nALL C++17 CHECKS PASSED in " << ms << " ms" << endl;
    return 0;
}
