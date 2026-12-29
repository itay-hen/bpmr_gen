// bpmr_gen.cpp -- UPMR closed-walk QMC sampling a reference measure built from local factors.
//
// Derived from upmr_gen.cpp (itay-hen/upmr-qmc). The physical weight of a closed walk is
// W = K(E_0..E_q) * prod_k d_{t_k}(z_k). This sampler draws walks from the reference weight
// B = |K| * prod_k b_{t_k}(z_k) with tables
//     b_t(z) = max(|d_t(z)|, floor_t),   floor_t = max(frel * a_t, fabs)   for boosted labels,
//     b_t(z) = |d_t(z)|                                                    otherwise,
// where a_t estimates max_z |d_t(z)|. A hop whose physical amplitude vanishes (a "hole") gets the
// floor only if its destination stays in the physical domain and sector, so the reference never
// leaves the sector being simulated. Estimators carry the correction factor R = W/B (complex,
// zero on walks that use a hole), and ratios of R-weighted sums give physical averages.
// frel = fabs = 0 with --sub 0 runs upmr_gen's chain, except that only structural zeros and
// exact cancellations count as holes, and subcycle moves are on by default
// whenever odd-parity closed walks exist.
//
// Original header of upmr_gen.cpp:
// upmr_gen.cpp -- model-agnostic UPMR closed-walk QMC (QMCofEverything_v17).
//
// Input: a spec file listing the components (fermion modes F, spin-S qudits "S d", bosons
// "B nmax") and the Hamiltonian as a sum of operator strings (cd c n | Sp Sm Sz | bd b nb),
// see gen_models.py. Everything else is derived automatically:
//   * each string's displacement vector (mod 2 for F, mod d for S, integer for B);
//   * D_0 = all zero-displacement strings; labels t = classes of strings with equal
//     displacement, d_t(z) = sum of their amplitudes on the departure state z (complex,
//     with Jordan--Wigner signs evaluated on the fly);
//   * the inverse label of each t (Hermitian pairing, checked numerically);
//   * subcycle templates = all minimal relations of length 3..tmax among the labels.
// Moves (as in upmr_qmc.cpp): basis (single component, grand-canonical only), basis shift
// by a label displacement, swap, pair, subcycle replacement, re-rooting, inner-loop
// reversal, segment exchange, worm. Sampling |w|, measuring with the complex phase of w.
//
// Build: c++ -O3 -std=c++17 -o bpmr_gen bpmr_gen.cpp

#include <cstring>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using std::vector; using std::string;
using cplx = std::complex<double>;

// ---------------------------------------------------------------- kernel (as upmr_qmc.cpp)
#include "edd.h"
#include <unordered_map>
static const int MAXC = 512;   // max number of components

// ---------------------------------------------------------------- generic model
enum { CD, C, NF, SP, SM, SZ, BD, B, NB };
struct Elem { int op, c; };
struct Str { cplx coef; vector<Elem> ops; int tag; };
struct Comp { char kind; int d; int nmax; double S; };
struct Label { vector<std::pair<int,int>> disp; int inv = -1; vector<int> strs; int tag = -1; };

#include "fermion_bits.hpp"

struct Model {
    bool molecular=false;
    vector<FermionBits> diagonal_bits, off_bits;
    uint64_t pack(const int* z) const {
        uint64_t bits=0;
        for (int i=0;i<nc;++i) bits |= uint64_t(z[i])<<i;
        return bits;
    }
    void compile_molecule() {
        if (nc<2 || nc>64 || nc%2 || !canonical || cons_names!=vector<string>{"sz"})
            throw std::runtime_error("expected canonical molecular spec, interleaved alpha/beta, <=64 modes and conserve sz");
        vector<double> sz(nc);
        for (auto& s:cons[0]) {
            if (s.ops.size()!=1 || s.ops[0].op!=NF) throw std::runtime_error("expected linear sz");
            sz[s.ops[0].c]+=s.coef.real();
        }
        for (int i=0;i<nc;++i)
            if (comps[i].kind!='F' || root0[i]<0 || root0[i]>1 || sz[i]!=(i%2 ? -.5 : .5))
                throw std::runtime_error("invalid molecular component, root or sz");
        for (auto& s:diag) diagonal_bits.emplace_back(s);
        for (auto& s:strs) off_bits.emplace_back(s);
        molecular=true;
    }
    cplx bits_amp(int t,uint64_t z) const {
        cplx a=0;
        for (int i:labels[t].strs) a+=off_bits[i].eval(z);
        return a;
    }
    vector<Comp> comps; int nc = 0; bool canonical = false; vector<int> root0;
    vector<string> tags; vector<Str> diag; vector<Label> labels;
    vector<string> obs_names; vector<vector<Str>> obs;
    vector<string> cons_names; vector<vector<Str>> cons;   // conserved diagonal quantities (root moves keep them)
    mutable std::unordered_map<string, double> Ecache;     // diagonal energy cache
    // The caches pay only when states recur (small state spaces, many strings per label). Each one
    // counts its hits over windows of 2^16 lookups and switches itself off for a window after a
    // window with a hit rate below 30% (then probes again); cached and computed values are identical.
    struct CacheGate {
        long look = 0, hit = 0; bool on = true; int off_windows = 0;
        bool use() const { return on; }
        void note(bool h) {
            if (!on) { if (++look >= 65536) { look = 0; on = true; } return; }
            look++; hit += h;
            if (look >= 65536) { on = hit >= 0.3 * look; look = hit = 0; if (!on) off_windows++; }
        }
    };
    mutable CacheGate Egate, Agate;
    bool use_cache_gate = true;
    vector<int> offtag;   // per tag: 1 if it owns labels
    // ---- reference tables
    vector<double> anorm;      // a_t: estimate of max_z |d_t(z)| (symmetric under t <-> tbar)
    vector<char> boosted;      // labels whose tables are raised
    double frel = 0, fabs_ = 0; bool fill_holes = true;

    int tag_id(const string& s) {
        for (size_t i = 0; i < tags.size(); i++) if (tags[i] == s) return i;
        tags.push_back(s); return tags.size() - 1;
    }
    static int opcode(const string& s) {
        static const char* nm[] = {"cd","c","n","Sp","Sm","Sz","bd","b","nb"};
        for (int i = 0; i < 9; i++) if (s == nm[i]) return i;
        fprintf(stderr, "unknown op %s\n", s.c_str()); exit(1);
    }
    static int shift(int op) { return (op == CD || op == SP || op == BD) ? 1 : (op == C || op == SM || op == B) ? -1 : 0; }
    int norm(int c, int x) const {
        const Comp& K = comps[c];
        if (K.kind == 'F') return ((x % 2) + 2) % 2;
        if (K.kind == 'S') return ((x % K.d) + K.d) % K.d;
        return x;
    }
    vector<std::pair<int,int>> disp_of(const Str& s) const {
        std::map<int,int> m; for (auto& e : s.ops) m[e.c] += shift(e.op);
        vector<std::pair<int,int>> r;
        for (auto& kv : m) { int x = norm(kv.first, kv.second); if (x) r.push_back({kv.first, x}); }
        return r;
    }
    vector<std::pair<int,int>> neg(const vector<std::pair<int,int>>& d) const {
        vector<std::pair<int,int>> r; for (auto& p : d) r.push_back({p.first, norm(p.first, -p.second)}); return r;
    }
    void load(const string& fn) {
        std::ifstream in(fn); if (!in) { fprintf(stderr, "cannot open %s\n", fn.c_str()); exit(1); }
        string line; std::map<vector<std::pair<int,int>>, int> idx;
        vector<Str> off;
        while (std::getline(in, line)) {
            std::istringstream is(line); string kw; is >> kw;
            if (kw == "comp") {
                string k; is >> k; Comp K{k[0], 2, 0, 0.5};
                if (k == "S") { is >> K.d; K.S = (K.d - 1) / 2.0; }
                if (k == "B") { is >> K.nmax; K.d = 0; }
                comps.push_back(K);
            } else if (kw == "canonical") { int x; is >> x; canonical = x; }
            else if (kw == "root") { int x; while (is >> x) root0.push_back(x); }
            else if (kw == "term" || kw == "obs" || kw == "conserve") {
                string tg; double re, im = 0; int k; is >> tg >> re; if (kw == "term") is >> im; is >> k;
                Str s; s.coef = cplx(re, im);
                for (int i = 0; i < k; i++) { string o; int c; is >> o >> c; s.ops.push_back({opcode(o), c}); }
                if (kw == "conserve") {
                    size_t j = 0; for (; j < cons_names.size(); j++) if (cons_names[j] == tg) break;
                    if (j == cons_names.size()) { cons_names.push_back(tg); cons.emplace_back(); }
                    cons[j].push_back(s);
                } else if (kw == "obs") {
                    size_t j = 0; for (; j < obs_names.size(); j++) if (obs_names[j] == tg) break;
                    if (j == obs_names.size()) { obs_names.push_back(tg); obs.emplace_back(); }
                    obs[j].push_back(s);
                } else { s.tag = tag_id(tg); off.push_back(s); }
            }
        }
        nc = comps.size();
        if (root0.size()!=size_t(nc)) throw std::runtime_error("wrong root length");
        auto check_ops=[&](const Str& s) {
            for (auto e:s.ops) if (e.c<0 || e.c>=nc) throw std::runtime_error("operator index out of range");
        };
        for (auto& s:off) check_ops(s);
        for (auto& group:obs) for (auto& s:group) check_ops(s);
        for (auto& group:cons) for (auto& s:group) check_ops(s);
        if (nc > MAXC) { fprintf(stderr, "too many components (%d > %d)\n", nc, MAXC); exit(1); }
        // obs and conserve strings are evaluated as diagonal functions of the basis state; an
        // off-diagonal string would silently return the amplitude to another state
        for (size_t j = 0; j < obs.size(); j++) for (auto& s : obs[j]) if (!disp_of(s).empty()) {
            fprintf(stderr, "obs %s contains an off-diagonal string; only diagonal observables are supported\n", obs_names[j].c_str()); exit(1); }
        for (size_t j = 0; j < cons.size(); j++) for (auto& s : cons[j]) if (!disp_of(s).empty()) {
            fprintf(stderr, "conserve %s contains an off-diagonal string; conserved quantities must be diagonal\n", cons_names[j].c_str()); exit(1); }
        for (auto& s : off) {
            auto d = disp_of(s);
            if (d.empty()) { diag.push_back(s); continue; }
            auto it = idx.find(d); int t;
            if (it == idx.end()) { t = labels.size(); idx[d] = t; labels.push_back(Label{d}); labels[t].tag = s.tag; }
            else t = it->second;
            labels[t].strs.push_back(labels.size() ? 0 : 0);
            labels[t].strs.back() = (int)strs.size(); strs.push_back(s);
            if (labels[t].tag != s.tag) labels[t].tag = tag_id("mixed");
        }
        for (auto& L : labels) {
            auto it = idx.find(neg(L.disp));
            if (it == idx.end()) { fprintf(stderr, "label without inverse: H not Hermitian?\n"); exit(1); }
            L.inv = it->second;
        }
        offtag.assign(tags.size(), 0); for (auto& L : labels) offtag[L.tag] = 1;
    }
    vector<Str> strs;
    // ---- tables for root moves (Sampler::eval_shift)
    // lab_acted[t]: components any string of label t acts on (any operator); lab_fodd[t]: fermion
    // components with odd displacement under t; diag_of_comp[c]: diagonal strings acting on c
    vector<vector<int>> lab_acted, lab_fodd, diag_of_comp;
    void prepare_shift_tables() {
        lab_acted.assign(labels.size(), {}); lab_fodd.assign(labels.size(), {}); diag_of_comp.assign(nc, {});
        for (size_t t = 0; t < labels.size(); t++) {
            std::set<int> a; for (int i : labels[t].strs) for (auto& e : strs[i].ops) a.insert(e.c);
            lab_acted[t].assign(a.begin(), a.end());
            for (auto& d : labels[t].disp) if (comps[d.first].kind == 'F' && (d.second & 1)) lab_fodd[t].push_back(d.first);
        }
        for (size_t i = 0; i < diag.size(); i++) {
            std::set<int> a; for (auto& e : diag[i].ops) a.insert(e.c);
            for (int c : a) diag_of_comp[c].push_back(i);
        }
    }
    bool fpar(const int* z, int c) const { int p = 0; for (int j = 0; j < c; j++) if (comps[j].kind == 'F') p ^= z[j]; return p; }
    // amplitude <z'|s|z> of one string; tmp receives z' (operators act right to left)
    cplx act(const Str& s, const int* z, int* tmp) const {
        std::copy(z, z + nc, tmp); cplx a = s.coef;
        for (int k = (int)s.ops.size() - 1; k >= 0; k--) {
            const Elem& e = s.ops[k]; int& v = tmp[e.c]; const Comp& K = comps[e.c];
            switch (e.op) {
                case CD: if (v == 1) return 0; if (fpar(tmp, e.c)) a = -a; v = 1; break;
                case C:  if (v == 0) return 0; if (fpar(tmp, e.c)) a = -a; v = 0; break;
                case NF: if (v == 0) return 0; break;
                case SP: { if (v == K.d - 1) return 0; double m = v - K.S; a *= std::sqrt(K.S*(K.S+1) - m*(m+1)); v++; break; }
                case SM: { if (v == 0) return 0; double m = v - K.S; a *= std::sqrt(K.S*(K.S+1) - m*(m-1)); v--; break; }
                case SZ: a *= (v - K.S); break;
                case BD: if (v >= K.nmax) return 0; a *= std::sqrt(v + 1.0); v++; break;
                case B:  if (v <= 0) return 0; a *= std::sqrt((double)v); v--; break;
                case NB: a *= (double)v; break;
            }
            if (a == 0.0) return 0;
        }
        return a;
    }
    double E_raw(const int* z) const {
        if (molecular) {
            uint64_t v=pack(z); double sum=0;
            for (auto& s:diagonal_bits) sum+=s.eval(v).real();
            return sum;
        }
        int tmp[MAXC]; double e = 0;
        for (auto& s : diag) e += act(s, z, tmp).real();
        return e;
    }
    double E(const int* z) const {
        if (use_cache_gate && !Egate.use()) { Egate.note(false); return E_raw(z); }
        string key((size_t)nc * sizeof(int), '\0'); std::memcpy(&key[0], z, (size_t)nc * sizeof(int));   // lossless key
        auto it = Ecache.find(key); Egate.note(it != Ecache.end()); if (it != Ecache.end()) return it->second;
        double e = E_raw(z);
        if (Ecache.size() > 500000) Ecache.clear();   // bounded memory (~60 MB)
        Ecache.emplace(std::move(key), e);
        return e;
    }
    double consval(int o, const int* z) const {
        int tmp[MAXC]; double e = 0;
        for (auto& s : cons[o]) e += act(s, z, tmp).real();
        return e;
    }
    // root moves must keep every conserved quantity (and, if canonical, the fermion number)
    bool same_sector(const int* z) const {
        if (canonical && nferm(z) != nferm(&root0[0])) return false;
        for (size_t o = 0; o < cons.size(); o++) if (std::fabs(consval(o, z) - consval(o, &root0[0])) > 1e-9) return false;
        return true;
    }
    double obsval(int o, const int* z) const {
        int tmp[MAXC]; double e = 0;
        for (auto& s : obs[o]) e += act(s, z, tmp).real();
        return e;
    }
    // d_t(z). Returns exactly 0 when every string vanishes structurally or the strings cancel
    // exactly. --zero_rel x > 0 also zeroes amplitudes that cancel to within x of the summed string
    // magnitudes; that changes the Hamiltonian and is off by default.
    double zero_rel = 0;
    // amplitude cache keyed by (label, state); bounded so that large state spaces do not exhaust memory
    mutable std::unordered_map<string, cplx> Acache;
    cplx amp_raw(int t, const int* z) const {
        int tmp[MAXC]; cplx a = 0; double sc = 0;
        for (int i : labels[t].strs) { cplx x = act(strs[i], z, tmp); a += x; sc += std::abs(x); }
        if (sc == 0 || std::abs(a) <= zero_rel * sc) return 0;
        return a;
    }
    cplx amp(int t, const int* z) const {
        if (molecular) return bits_amp(t,pack(z));
        if (use_cache_gate && !Agate.use()) { Agate.note(false); return amp_raw(t, z); }
        string key((size_t)nc * sizeof(int) + sizeof(int), '\0');
        std::memcpy(&key[0], z, (size_t)nc * sizeof(int)); std::memcpy(&key[(size_t)nc * sizeof(int)], &t, sizeof(int));
        auto it = Acache.find(key); Agate.note(it != Acache.end()); if (it != Acache.end()) return it->second;
        cplx a = amp_raw(t, z);
        if (Acache.size() < 4000000) Acache.emplace(std::move(key), a);
        return a;
    }
    void apply(int t, int* z) const { for (auto& d : labels[t].disp) z[d.first] = norm(d.first, z[d.first] + d.second); }
    // reference magnitude of hop t from z, given the physical amplitude d = d_t(z)
    double bref(int t, const int* z, cplx d) const {
        double ad = std::abs(d);
        if (!boosted[t]) return ad;
        double fl = std::max(frel * anorm[t], fabs_);
        if (ad >= fl) return ad;
        if (ad == 0) {
            if (!fill_holes) return 0;
            int tmp[MAXC]; std::copy(z, z + nc, tmp); apply(t, tmp);
            // both endpoints must lie in the physical sector, so that the rule is symmetric under t <-> tbar
            if (!in_domain(tmp) || !same_sector(tmp) || !same_sector(z)) return 0;
        }
        return fl;
    }
    // certified upper bound on |d_t(z)|: sum over strings of |coef| times the largest factor of each op
    double label_bound(int t) const {
        double tot = 0;
        for (int i : labels[t].strs) {
            double a = std::abs(strs[i].coef);
            for (auto& e : strs[i].ops) {
                const Comp& K = comps[e.c];
                switch (e.op) {
                    case SP: case SM: { double mx = 0; for (int v = 0; v < K.d; v++) { double mm = v - K.S; mx = std::max(mx, std::sqrt(std::max(0.0, K.S*(K.S+1) - mm*(mm+1)))); } a *= mx; break; }
                    case SZ: a *= K.S; break;
                    case BD: case B: a *= std::sqrt((double)K.nmax); break;
                    case NB: a *= (double)K.nmax; break;
                    default: break;
                }
            }
            tot += a;
        }
        return tot;
    }
    // a_t: "bound" uses label_bound; "sample" uses the largest |d_t| seen on random basis states
    // (capped by the bound). Symmetrized so that b_tbar(pi_t z) = b_t(z).
    void estimate_norms(std::mt19937_64& rng, const string& mode, int ntrial) {
        int M = labels.size(); anorm.assign(M, 0);
        for (int t = 0; t < M; t++) anorm[t] = label_bound(t);
        if (mode == "sample") {
            vector<double> mx(M, 0); vector<int> z(nc);
            for (int n = 0; n < ntrial; n++) {
                for (int c = 0; c < nc; c++) {
                    int r = comps[c].kind == 'F' ? 2 : comps[c].kind == 'S' ? comps[c].d : comps[c].nmax + 1;
                    z[c] = std::uniform_int_distribution<int>(0, r - 1)(rng);
                }
                for (int t = 0; t < M; t++) mx[t] = std::max(mx[t], std::abs(amp(t, &z[0])));
            }
            for (int t = 0; t < M; t++) if (mx[t] > 0) anorm[t] = std::min(anorm[t], mx[t]);
        }
        for (int t = 0; t < M; t++) { double a = std::max(anorm[t], anorm[labels[t].inv]); anorm[t] = anorm[labels[t].inv] = a; }
    }
    // Do flips and exchanges of single modes connect every state of the sector? Sufficient condition:
    // all components are fermions, the conserved quantities are linear in the occupations, and the
    // distinct nonzero vectors of coefficients (one entry per quantity, plus 1 at fixed fermion number)
    // are linearly independent. The number of fermions among the modes sharing a vector is then fixed.
    bool root_moves_cover_sector() const {
        const size_t K = cons.size() + canonical;
        vector<vector<double>> v(nc, vector<double>(K, 0));
        for (int c = 0; c < nc; c++) { if (comps[c].kind != 'F') return false; if (canonical) v[c][K-1] = 1; }
        for (size_t o = 0; o < cons.size(); o++) for (auto& s : cons[o]) {
            if (s.ops.size() != 1 || s.ops[0].op != NF) return false;
            v[s.ops[0].c][o] += s.coef.real();
        }
        std::set<vector<double>> distinct(v.begin(), v.end()); distinct.erase(vector<double>(K, 0));
        vector<vector<double>> a(distinct.begin(), distinct.end()); size_t rank = 0;
        for (size_t k = 0; k < K && rank < a.size(); k++) {
            size_t p = rank; for (size_t i = rank; i < a.size(); i++) if (std::fabs(a[i][k]) > std::fabs(a[p][k])) p = i;
            if (std::fabs(a[p][k]) < 1e-9) continue;
            std::swap(a[p], a[rank]);
            for (size_t i = rank + 1; i < a.size(); i++) { double f = a[i][k] / a[rank][k]; for (size_t j = k; j < K; j++) a[i][j] -= f * a[rank][j]; }
            rank++;
        }
        return rank == a.size();
    }
    int nferm(const int* z) const { int n = 0; for (int c = 0; c < nc; c++) if (comps[c].kind == 'F') n += z[c]; return n; }
    bool in_domain(const int* z) const {
        for (int c = 0; c < nc; c++) if (comps[c].kind == 'B' && (z[c] < 0 || z[c] > comps[c].nmax)) return false;
        return true;
    }
    // numerical check of the Hermitian pairing d_tbar(pi_t z) = conj d_t(z) on random states
    long selftest(std::mt19937_64& rng, int ntrial) const {
        long bad = 0; vector<int> z(nc), z2(nc);
        for (int n = 0; n < ntrial; n++) {
            for (int c = 0; c < nc; c++) {
                int r = comps[c].kind == 'F' ? 2 : comps[c].kind == 'S' ? comps[c].d : comps[c].nmax + 1;
                z[c] = std::uniform_int_distribution<int>(0, r - 1)(rng);
            }
            // cached diagonal energy must equal a direct evaluation (catches cache-key collisions)
            { int tmp[MAXC]; double ed = 0; for (auto& sd : diag) ed += act(sd, &z[0], tmp).real();
              if (std::fabs(E(&z[0]) - ed) > 1e-9 * (1 + std::fabs(ed))) bad++; }
            for (size_t t = 0; t < labels.size(); t++) {
                cplx a = amp(t, &z[0]); z2 = z; apply(t, &z2[0]);
                if (!in_domain(&z2[0])) { if (a != 0.0) bad++; continue; }
                cplx b = amp(labels[t].inv, &z2[0]);
                if (molecular && a!=amp_raw(t,z.data())) bad++;
                if (std::abs(b - std::conj(a)) > 1e-12) bad++;
                if (!anorm.empty() && std::fabs(bref(t, &z[0], a) - bref(labels[t].inv, &z2[0], b)) > 1e-12) bad++;
            }
        }
        return bad;
    }
};

// ---------------------------------------------------------------- sampler
// per hop k of the walk: log of the reference magnitude b_k, log(|d_k|/b_k) (0 at a hole), the phase
// d_k/|d_k| (1 at a hole) and whether d_k = 0
struct Eval { bool ok; double logw; double ldd = 0, lamp = 0; cplx ph; cplx R; vector<double> En; vector<int> states;
              vector<double> hlb, hlr; vector<cplx> hph; vector<char> hhole; };

struct Sampler {
    Model& m; double beta; std::mt19937_64 rng; int nc;
    vector<int> root, word; double logw = 0, ldd = 0; cplx ph = 1; cplx R = 1; vector<double> En; vector<int> st;
    vector<double> hlb, hlr; vector<cplx> hph; vector<char> hhole;   // per-hop data of the current walk (see Eval)
    Eval prop;                                                         // proposal buffer, swapped in on acceptance
    bool reuse_walk = true; long n_hops = 0, n_hops_reused = 0;
    void adopt(Eval& e) {   // make e the current walk (e's buffers are swapped out)
        logw = e.logw; ldd = e.ldd; ph = e.ph; R = e.R;
        En.swap(e.En); st.swap(e.states); hlb.swap(e.hlb); hlr.swap(e.hlr); hph.swap(e.hph); hhole.swap(e.hhole);
    }
    bool use_sub = false, use_nonlocal = false, use_worm = false; double mu = 1.0, kappa = 1.0, log_lambda = 0;
    bool use_root_exchange = false, use_root_flip = false;        // root moves under constraints (generic mode)
    bool use_reroot = false, use_rev = false, use_exch = false;   // individual nonlocal moves
    bool use_sep = false, use_rot = false;                         // separated pairs, open-word rotation
    // targeted loop insertion/removal: closed segments drawn from the orderings of the templates,
    // restricted to those whose every hop has positive sampling weight from the insertion state
    bool use_loop = false; vector<vector<int>> seqs; std::set<vector<int>> seqset; vector<int> seq_lens;
    vector<vector<int>> seqs_by_first;
    struct TrieNode { vector<std::pair<int,int>> kids; int seq = -1; };   // (label, child node), sequence index at a leaf
    vector<TrieNode> trie;
    vector<vector<int>> templ; vector<int> templ_inv;
    std::map<string, std::pair<long,long>> stats; long weight_check_fail = 0;

    Sampler(Model& mm, double b, unsigned long seed) : m(mm), beta(b), rng(seed) {
        nc = m.nc; root = m.root0;
        auto e = eval(root, word); adopt(e);
    }
    double U() { return std::uniform_real_distribution<double>(0, 1)(rng); }
    int Ri(int n) { return std::uniform_int_distribution<int>(0, n - 1)(rng); }
    bool closed_of(const vector<int>& s, int q) const { for (int c = 0; c < nc; c++) if (s[(size_t)q*nc+c] != s[c]) return false; return true; }
    // ldd_known: log|K| of the walk's energies when the caller knows them to be a permutation of
    // the current ones (reversal, exchange), so the divided difference need not be recomputed
    // kernel = false: leave e.ldd unset (NaN) and e.logw = e.lamp; metro() supplies the divided
    // difference through the incremental path (kprop)
    Eval eval(const vector<int>& r, const vector<int>& w, double ldd_known = NAN, bool kernel = true) {
        Eval e; eval_into(e, r, w, ldd_known, kernel, false); return e;
    }
    // reuse = true: hops shared with the current walk are copied instead of recomputed. The common
    // prefix of the two words (same root) has the same states; after the differing middle, the common
    // suffix has the same states too if the states agree where it starts (hops are injective, so one
    // comparison decides it). Local moves then cost O(middle) amplitude and energy evaluations.
    void eval_into(Eval& e, const vector<int>& r, const vector<int>& w, double ldd_known, bool kernel, bool reuse) {
        e.ok = true; e.R = 0; const int q = w.size(), qo = word.size();
        e.states.resize((size_t)(q + 1) * nc); e.En.resize(q + 1);
        e.hlb.resize(q); e.hlr.resize(q); e.hph.resize(q); e.hhole.resize(q);
        int p = 0, sfx = 0;
        if (reuse && r == root && (int)En.size() == qo + 1) {
            while (p < q && p < qo && w[p] == word[p]) p++;
            while (sfx < q - p && sfx < qo - p && w[q - 1 - sfx] == word[qo - 1 - sfx]) sfx++;
            std::copy(st.begin(), st.begin() + (size_t)(p + 1) * nc, e.states.begin());
            std::copy(En.begin(), En.begin() + p + 1, e.En.begin());
            std::copy(hlb.begin(), hlb.begin() + p, e.hlb.begin()); std::copy(hlr.begin(), hlr.begin() + p, e.hlr.begin());
            std::copy(hph.begin(), hph.begin() + p, e.hph.begin()); std::copy(hhole.begin(), hhole.begin() + p, e.hhole.begin());
        } else { std::copy(r.begin(), r.end(), e.states.begin()); e.En[0] = m.E(&e.states[0]); }
        const int splice = sfx > 0 ? q - sfx : -1, jo = qo - sfx;   // splice position in the new and the old walk
        auto try_splice = [&](int k) {   // state k of the new walk is known
            if (k != splice || !std::equal(&e.states[(size_t)k * nc], &e.states[(size_t)k * nc] + nc, &st[(size_t)jo * nc])) return false;
            std::copy(st.begin() + (size_t)jo * nc, st.end(), e.states.begin() + (size_t)k * nc);
            std::copy(En.begin() + jo, En.end(), e.En.begin() + k);
            std::copy(hlb.begin() + jo, hlb.end(), e.hlb.begin() + k); std::copy(hlr.begin() + jo, hlr.end(), e.hlr.begin() + k);
            std::copy(hph.begin() + jo, hph.end(), e.hph.begin() + k); std::copy(hhole.begin() + jo, hhole.end(), e.hhole.begin() + k);
            return true;
        };
        int done_to = q;
        if (try_splice(p)) done_to = p;
        else for (int k = p; k < q; k++) {
            int* cur = &e.states[(size_t)k*nc]; int* nxt = &e.states[(size_t)(k+1)*nc];
            cplx d = m.amp(w[k], cur); double ad = std::abs(d);
            double b = m.anorm.empty() ? ad : m.bref(w[k], cur, d);
            if (!(b > 0)) { e.ok = false; e.logw = -INFINITY; return; }
            e.hlb[k] = std::log(b); e.hhole[k] = ad == 0;
            if (ad == 0) { e.hlr[k] = 0; e.hph[k] = 1; } else { e.hlr[k] = std::log(ad / b); e.hph[k] = d / ad; }
            std::copy(cur, cur + nc, nxt); m.apply(w[k], nxt);
            if (!m.in_domain(nxt)) { e.ok = false; e.logw = -INFINITY; return; }
            e.En[k+1] = m.E(nxt);
            if (try_splice(k + 1)) { done_to = k + 1; break; }
        }
        n_hops += q; n_hops_reused += q - (done_to - p);
        finish_eval(e, q, ldd_known, kernel);
    }
    // ---- root moves: every state shifted by one displacement delta (z'_k = z_k + delta, same word)
    // Only what delta can change is recomputed. With C the components delta changes:
    //  * E(z'_k) = E(z_k) + sum over diagonal strings s acting on C of [s(z'_k) - s(z_k)] (diagonal
    //    strings have an even number of fermion operators per mode, so their Jordan-Wigner signs cancel);
    //  * a hop whose label acts on no component of C has the same |d|, the same reference b (b depends
    //    on z only through |d| unless the hop is a hole, which is recomputed), and its phase times
    //    sigma_t = (-1)^(sum over the label's odd fermion displacements c of the number of fermion
    //    components below c that delta flips); sigma_t is the same for every string of the label;
    //  * every other hop is recomputed.
    // Differences are used only when cheaper than direct evaluation (energy cache bypassed, touching
    // strings < half of all); the energies then carry rounding, and refresh() re-evaluates the walk
    // directly once per sweep after such moves. --cheap_root 0 turns this off; --walk_check 1 compares with eval.
    bool cheap_root = true, shifted_since_refresh = false; long n_root_hops = 0, n_root_hops_kept = 0;
    vector<int> sh_delta, sh_C, sh_diag, sh_stamp, sh_below; int sh_gen = 0;
    bool shift_used_diff = false;   // set by eval_shift when the proposal's energies came from differences
    // noinline: inlining these into metro/main cost ~15% on small molecular runs (code layout)
    __attribute__((noinline)) bool eval_shift(Eval& e, const vector<int>& r2) {
        const int q = word.size(); shift_used_diff = false;
        sh_delta.assign(nc, 0); sh_C.clear();
        for (int c = 0; c < nc; c++) {
            int d = m.comps[c].kind == 'B' ? r2[c] - root[c] : m.norm(c, r2[c] - root[c]);
            if (d) { sh_delta[c] = d; sh_C.push_back(c); }
        }
        if (sh_C.empty()) return false;
        // diagonal strings touching C (deduplicated), and fermion flips below each component
        if ((int)sh_stamp.size() != (int)m.diag.size()) sh_stamp.assign(m.diag.size(), 0);
        sh_gen++; sh_diag.clear();
        for (int c : sh_C) for (int i : m.diag_of_comp[c]) if (sh_stamp[i] != sh_gen) { sh_stamp[i] = sh_gen; sh_diag.push_back(i); }
        sh_below.assign(nc + 1, 0);
        for (int c = 0; c < nc; c++) sh_below[c + 1] = sh_below[c] + (m.comps[c].kind == 'F' && (sh_delta[c] & 1));
        e.ok = true; e.R = 0;
        e.states.resize((size_t)(q + 1) * nc); e.En.resize(q + 1);
        e.hlb.resize(q); e.hlr.resize(q); e.hph.resize(q); e.hhole.resize(q);
        int tmp[MAXC];
        // energy differences only when cheaper than direct evaluation: the energy cache is bypassed
        // (low hit rate) and the strings touching C are fewer than half of all diagonal strings
        const bool by_diff = (m.use_cache_gate && !m.Egate.use()) && 2 * sh_diag.size() < m.diag.size();
        if (by_diff) shift_used_diff = true;
        for (int k = 0; k <= q; k++) {
            const int* z = &st[(size_t)k * nc]; int* z2 = &e.states[(size_t)k * nc];
            std::copy(z, z + nc, z2);
            for (int c : sh_C) {
                z2[c] = m.comps[c].kind == 'B' ? z[c] + sh_delta[c] : m.norm(c, z[c] + sh_delta[c]);
                if (m.comps[c].kind == 'B' && (z2[c] < 0 || z2[c] > m.comps[c].nmax)) { e.ok = false; e.logw = -INFINITY; return true; }
            }
            if (by_diff) {
                double dE = 0;
                for (int i : sh_diag) dE += m.act(m.diag[i], z2, tmp).real() - m.act(m.diag[i], z, tmp).real();
                e.En[k] = En[k] + dE;
            } else e.En[k] = m.E(z2);
        }
        for (int k = 0; k < q; k++) {
            const int t = word[k]; bool touch = false;
            for (int c : m.lab_acted[t]) if (sh_delta[c]) { touch = true; break; }
            if (!touch && !hhole[k]) {
                int f = 0; for (int c : m.lab_fodd[t]) f += sh_below[c];
                e.hlb[k] = hlb[k]; e.hlr[k] = hlr[k]; e.hhole[k] = 0; e.hph[k] = (f & 1) ? -hph[k] : hph[k];
                n_root_hops_kept++;
            } else {
                const int* cur = &e.states[(size_t)k * nc];
                cplx d = m.amp(t, cur); double ad = std::abs(d);
                double b = m.anorm.empty() ? ad : m.bref(t, cur, d);
                if (!(b > 0)) { e.ok = false; e.logw = -INFINITY; return true; }
                e.hlb[k] = std::log(b); e.hhole[k] = ad == 0;
                if (ad == 0) { e.hlr[k] = 0; e.hph[k] = 1; } else { e.hlr[k] = std::log(ad / b); e.hph[k] = d / ad; }
            }
            n_root_hops++;
        }
        finish_eval(e, q, NAN, false);
        return true;
    }
    void finish_eval(Eval& e, int q, double ldd_known, bool kernel) {
        double la = 0, lr = 0; bool hole = false; e.ph = 1;
        for (int k = 0; k < q; k++) { la += e.hlb[k]; lr += e.hlr[k]; e.ph *= e.hph[k]; hole |= (bool)e.hhole[k]; }
        if (q % 2) e.ph = -e.ph;
        e.R = hole ? cplx(0) : e.ph * std::exp(lr);
        e.lamp = la + q*log_lambda;
        if (!closed_of(e.states,q)) {
            e.lamp+=std::log(mu);
            if (kappa!=1) {
                int distance=0;
                for (int i=0;i<nc;++i) distance+=e.states[i]!=e.states[(size_t)q*nc+i];
                e.lamp+=distance*std::log(kappa);
            }
        }
        e.ldd = !std::isnan(ldd_known) ? ldd_known : kernel ? log_edd(e.En, beta) : NAN;
        e.logw = e.lamp + (std::isnan(e.ldd) ? 0.0 : e.ldd);
    }
    // direct re-evaluation of the current walk (after root moves, whose energies carry rounding)
    void refresh() { if (shifted_since_refresh) refresh_slow(); }
    __attribute__((noinline)) void refresh_slow() {
        shifted_since_refresh = false;
        Eval e = eval(root, word); adopt(e); ds_stale = true; Esorted.clear();
    }
    // ---- divided differences of proposals
    // Exact shortcuts (opt-in with --kfast 1, implied by --dds 1): a proposal whose energy multiset is
    // unchanged keeps the current divided difference (it is symmetric in its nodes), and a root move
    // that shifts every energy by one constant c uses f[E + c] = e^{-beta c} f[E]. Off by default:
    // detecting them sorts the proposal's energies, which costs about what it saves (H4, rtfim_L8,
    // TFIM L = 32: 0-18% slower). Multiset-preserving moves (reversal, exchange) reuse the divided
    // difference regardless.
    // Incremental Taylor state (book ch. 9, sec:aexp-update; edd.h DDState), opt-in with --dds 1: the
    // current energies are also held as a state DS, and a proposal is an O(M) update of a copy by the
    // removed and added nodes (M ~ e beta spread + 40), accepted if its running error bound stays below
    // --dds_tol; a build on the proposal's energies stands in when DS is stale, misses a new node or
    // loses accuracy. It is off by default because it does not pay in the sampler as it stands: about
    // half of all proposals are root moves, which move every energy by a different amount, so DS is
    // rebuilt after most accepted root moves, and a build costs as much as log_edd (measured on H4,
    // LiH, random TFIM chains up to L = 64 and q ~ 270: 10-90% slower). It would pay with cheap root
    // moves or long walks updated mostly by local moves. --dds_check 1 compares every proposal's
    // divided difference with log_edd.
    bool walk_check = false; long walk_check_fail = 0;
    bool use_kfast = false, use_dds = false; double dds_tol = 1e-10; bool dds_check = false; long dds_check_fail = 0;
    DDState DS, DS2; bool ds_stale = true; int kmode = 0; double kshift = 0;
    vector<double> Esorted, sb, krem, kadd;
    long n_same = 0, n_shift = 0, n_inc = 0, n_full = 0, n_build = 0, n_inacc = 0, n_cover = 0;
    void sort_into(const vector<double>& E, vector<double>& out) const { out.assign(E.begin(), E.end()); std::sort(out.begin(), out.end()); }
    // cost of log_edd on E (iterations x vector length), and of an incremental step with nupd updates
    double cost_full(const vector<double>& E) const {
        double lo = E[0], hi = E[0]; for (double x : E) { lo = std::min(lo, x); hi = std::max(hi, x); }
        double q = E.size() - 1, am = beta * (hi - lo), s = std::max({1.0, am, q / 2.718281828459045});
        return (q + 1) * (std::max(q, am + s) + 2);
    }
    // cost of an incremental step with nupd updates on a fresh state of the walk's spread
    double cost_inc(int nupd) const {
        double M = DS.valid && !ds_stale ? DS.M : 2.718281828459045 * 1.2 * beta * (Esorted.back() - Esorted.front()) + 45;
        return (3.0 * nupd + 2.0) * M;
    }
    double kprop(const vector<double>& E2, bool root_move) {
        kmode = 0;
        if (!use_kfast) { kmode = 2; n_full++; return log_edd(E2, beta); }
        if (Esorted.size() != En.size()) sort_into(En, Esorted);
        sort_into(E2, sb);
        krem.clear(); kadd.clear();
        for (size_t i = 0, j = 0; i < Esorted.size() || j < sb.size();) {
            if (j == sb.size() || (i < Esorted.size() && Esorted[i] < sb[j])) krem.push_back(Esorted[i++]);
            else if (i == Esorted.size() || sb[j] < Esorted[i]) kadd.push_back(sb[j++]);
            else { i++; j++; }
        }
        if (krem.empty() && kadd.empty()) { n_same++; return ldd; }
        if (root_move && E2.size() == En.size()) {     // every energy moved by the same constant?
            const double c = E2[0] - En[0]; bool uni = true;
            for (size_t k = 1; k < E2.size() && uni; k++) if (E2[k] - En[k] != c) uni = false; // beta can magnify tiny differences
            if (uni) { kmode = 3; kshift = -beta * c; n_shift++; return ldd + kshift; }
        }
        // the state pays when its steady-state update is cheaper than log_edd; a build (needed when the
        // state is stale, misses a new node, or loses accuracy) costs about as much as log_edd and
        // gives the proposal's value with a fresh state
        const int nupd = krem.size() + kadd.size();
        if (use_dds && cost_inc(nupd) < cost_full(E2)) {
            const double lb = (E2.size() - 1) * std::log(beta);
            if (DS.valid && !ds_stale) {
                bool ok = true;
                for (double x : kadd) if (!DS.covers(-beta * x)) ok = false;
                if (!ok) n_cover++;
                else {
                    DS2.copy_from(DS);
                    for (double x : kadd) DS2.add(-beta * x);
                    for (double x : krem) DS2.remove(-beta * x);
                    if (DS2.accurate(dds_tol)) { kmode = 1; n_inc++; return lb + DS2.log_value(); }
                    n_inacc++;
                }
            }
            if (DS2.build(E2.data(), E2.size(), beta)) { kmode = 1; n_build++; return lb + DS2.log_value(); }
        }
        kmode = 2; n_full++; return log_edd(E2, beta);
    }
    void kcommit(const vector<double>& E2) {
        if (kmode == 0 || !use_kfast) { kmode = 0; return; }       // same multiset (DS, Esorted stay valid), or nothing tracked
        if (kmode == 1) { std::swap(DS, DS2); ds_stale = false; }
        else if (kmode == 2) ds_stale = true;
        else if (kmode == 3 && use_dds && DS.valid && !ds_stale) { DS.sig += kshift; DS.xmax_ok += kshift; }
        if (kmode == 3) sort_into(E2, Esorted); else Esorted.swap(sb);
        kmode = 0;
    }
    // log|K| of the current walk without node E_0, for the energy estimator: one O(M) removal from a
    // copy of DS when that is cheap and accurate, otherwise log_edd on E_1..E_q
    double ldd_without_first() {
        const int q = En.size() - 1;
        if (use_dds && DS.valid && !ds_stale && cost_inc(1) < cost_full(En)) {
            DS2.copy_from(DS); DS2.remove(-beta * En[0]);
            if (DS2.accurate(dds_tol)) {
                double v = (q - 1) * std::log(beta) + DS2.log_value();
                if (dds_check) { vector<double> E1(En.begin() + 1, En.end()); double f = log_edd(E1, beta); if (std::fabs(f - v) > 1e-8 * std::max(1.0, std::fabs(f))) dds_check_fail++; }
                return v;
            }
        }
        vector<double> E1(En.begin() + 1, En.end()); return log_edd(E1, beta);
    }
    bool is_closed() const { return closed_of(st, (int)word.size()); }
    bool metro(const vector<int>& r2, const vector<int>& w2, double logR, const char* nm, bool expect_equal = false) {
        auto& s = stats[nm]; s.first++;
        // multiset-preserving moves reuse the current divided difference (it is symmetric in its
        // nodes); every other move gets it from kprop (incremental when that is cheaper)
        Eval& e = prop; bool shifted = false;
        if (cheap_root && !expect_equal && r2 != root && w2 == word && (int)st.size() == (int)(word.size() + 1) * nc) shifted = eval_shift(e, r2);
        if (!shifted) eval_into(e, r2, w2, expect_equal ? ldd : NAN, false, reuse_walk);
        // a rejected walk must be invalid under a direct evaluation too
        if (!e.ok) { if (walk_check && eval(r2, w2, NAN, false).ok) walk_check_fail++; return false; }
        if (walk_check) {
            Eval f = eval(r2, w2, NAN, false); bool bad = f.states != e.states || std::fabs(f.lamp - e.lamp) > 1e-9 * (1 + std::fabs(f.lamp))
                || std::abs(f.R - e.R) > 1e-9 * (1 + std::abs(f.R)) || std::abs(f.ph - e.ph) > 1e-9;
            for (size_t k = 0; k < f.En.size() && !bad; k++) if (std::fabs(f.En[k] - e.En[k]) > 1e-9 * (1 + std::fabs(f.En[k]))) bad = true;
            if (bad) walk_check_fail++;
        }
        if (!expect_equal) {
            e.ldd = kprop(e.En, w2 == word);
            if (dds_check) { double full = log_edd(e.En, beta); if (std::fabs(full - e.ldd) > 1e-8 * std::max(1.0, std::fabs(full))) dds_check_fail++; }
        } else kmode = 0;
        e.logw = e.lamp + e.ldd;
        if (expect_equal && std::fabs(e.logw - logw) > 1e-8) weight_check_fail++;
        double a = e.logw - logw + logR;
        if (a >= 0 || U() < std::exp(a)) {
            kcommit(e.En);
            root = r2; word = w2; adopt(e); if (shifted && shift_used_diff) shifted_since_refresh = true; s.second++; return true;
        }
        kmode = 0;   // the current state DS is untouched by a proposal
        return false;
    }
    // ---- moves
    void basis_comp() {
        vector<int> r2 = root; int c = Ri(nc); int d = U() < 0.5 ? 1 : -1;
        r2[c] = m.norm(c, r2[c] + d);
        if (!m.in_domain(&r2[0]) || !m.same_sector(&r2[0])) { stats["basis"].first++; return; }
        metro(r2, word, 0, "basis");
    }
    // Exchange the occupations of an occupied and an empty fermion mode in every state of the walk.
    // Keeps the fermion number, whether or not the Hamiltonian connects the two root states. The
    // numbers of occupied and empty modes do not change, so the proposal is symmetric.
    void basis_exchange() {
        vector<int> occ, emp;
        for (int c = 0; c < nc; c++) if (m.comps[c].kind == 'F') (root[c] ? occ : emp).push_back(c);
        if (occ.empty() || emp.empty()) return;
        vector<int> r2 = root; r2[occ[Ri(occ.size())]] = 0; r2[emp[Ri(emp.size())]] = 1;
        if (!m.same_sector(&r2[0])) { stats["basis_exch"].first++; return; }
        metro(r2, word, 0, "basis_exch");
    }
    void basis_label() {                 // shift every state of the walk by a label displacement
        vector<int> r2 = root; m.apply(Ri(m.labels.size()), &r2[0]);
        // a Z_2 displacement does not fix the direction of a hop: stay in the fermion-number sector
        if (!m.in_domain(&r2[0]) || !m.same_sector(&r2[0])) { stats["basis_lab"].first++; return; }
        metro(r2, word, 0, "basis_lab");
    }
    void swap_move() {
        int q = word.size(); if (q < 2) return;
        int j = Ri(q - 1); if (word[j] == word[j+1]) return;
        vector<int> w2 = word; std::swap(w2[j], w2[j+1]); metro(root, w2, 0, "swap");
    }
    void pair_move() {
        const double pdel = 0.5; int M = m.labels.size(); int q = word.size();
        if (U() < 1 - pdel) {
            int t = Ri(M); int g = Ri(q + 1); vector<int> w2 = word; w2.insert(w2.begin() + g, {t, m.labels[t].inv});
            metro(root, w2, std::log(pdel / (1 - pdel) * M), "pair_ins");
        } else {
            if (q < 2) { stats["pair_del"].first++; return; }
            int j = Ri(q - 1); if (word[j+1] != m.labels[word[j]].inv) { stats["pair_del"].first++; return; }
            vector<int> w2 = word; w2.erase(w2.begin() + j, w2.begin() + j + 2);
            metro(root, w2, std::log((1 - pdel) / pdel / M), "pair_del");
        }
    }
    // Separated pair insertion/deletion: insert c and cbar at two gaps a <= b, translating the walk
    // between them by v_c. Insertion: c uniform among M labels, (a,b) uniform among the (q+1)(q+2)/2
    // gap pairs, realized as positions j < k of c and cbar in the new word (a = j, b = k-1). Deletion:
    // positions j < k uniform among the C(q,2) pairs, rejected unless (i_j, i_k) = (t, tbar). The
    // position counts cancel, so the acceptance is that of adjacent pairs.
    void sep_pair_move() {
        const double pdel = 0.5; int M = m.labels.size(); int q = word.size();
        if (U() < 1 - pdel) {
            int j = Ri(q + 2), k = Ri(q + 1); if (k >= j) k++; else std::swap(j, k);   // j < k uniform
            int c = Ri(M); vector<int> w2; w2.reserve(q + 2);
            w2.insert(w2.end(), word.begin(), word.begin() + j); w2.push_back(c);
            w2.insert(w2.end(), word.begin() + j, word.begin() + k - 1); w2.push_back(m.labels[c].inv);
            w2.insert(w2.end(), word.begin() + k - 1, word.end());
            metro(root, w2, std::log(pdel / (1 - pdel) * M), "sep_ins");
        } else {
            if (q < 2) { stats["sep_del"].first++; return; }
            int j = Ri(q), k = Ri(q - 1); if (k >= j) k++; else std::swap(j, k);
            if (word[k] != m.labels[word[j]].inv) { stats["sep_del"].first++; return; }
            vector<int> w2 = word; w2.erase(w2.begin() + k); w2.erase(w2.begin() + j);
            metro(root, w2, std::log((1 - pdel) / pdel / M), "sep_del");
        }
    }
    // Open-word rotation (open words only; a null step on closed words): advance moves the first
    // label to the end and the root to z_1; retreat moves the last label to the front and the root
    // to z_0 - v_{k_l}. Head displacement is preserved; symmetric proposal.
    void rotate_move() {
        int q = word.size(); if (q < 1 || is_closed()) return;
        vector<int> r2, w2;
        if (U() < 0.5) {
            r2.assign(st.begin() + nc, st.begin() + 2 * nc);
            w2.assign(word.begin() + 1, word.end()); w2.push_back(word[0]);
            metro(r2, w2, 0, "rot_adv");
        } else {
            r2 = root; m.apply(m.labels[word[q-1]].inv, &r2[0]);
            if (!m.in_domain(&r2[0])) { stats["rot_ret"].first++; return; }
            w2.push_back(word[q-1]); w2.insert(w2.end(), word.begin(), word.end() - 1);
            metro(r2, w2, 0, "rot_ret");
        }
    }
    void make_seqs() {
        seqs.clear(); seqset.clear(); seq_lens.clear(); seqs_by_first.assign(m.labels.size(), {});
        std::set<int> lens;
        for (auto& T : templ) {
            vector<int> w; for (size_t t = 0; t < T.size(); t++) for (int k = 0; k < T[t]; k++) w.push_back(t);
            if (w.size() > 8) continue;                       // keep the ordering enumeration bounded
            std::sort(w.begin(), w.end());
            do { if (seqset.insert(w).second) { seqs_by_first[w[0]].push_back(seqs.size()); seqs.push_back(w); lens.insert(w.size()); } }
            while (std::next_permutation(w.begin(), w.end()));
        }
        seq_lens.assign(lens.begin(), lens.end());
        trie.assign(1, TrieNode());
        for (size_t i = 0; i < seqs.size(); i++) {
            int n = 0;
            for (int t : seqs[i]) {
                int c = -1; for (auto& k : trie[n].kids) if (k.first == t) { c = k.second; break; }
                if (c < 0) { c = trie.size(); trie[n].kids.push_back({t, c}); trie.push_back(TrieNode()); }
                n = c;
            }
            trie[n].seq = i;
        }
    }
    void trie_walk(int n, int* z, double w, vector<int>& out, vector<double>& wout) const {
        if (trie[n].seq >= 0) { out.push_back(trie[n].seq); wout.push_back(w); }
        int nxt[MAXC];
        for (auto& k : trie[n].kids) {
            int t = k.first; cplx d = m.amp(t, z); double b = m.anorm.empty() ? std::abs(d) : m.bref(t, z, d);
            if (!(b > 0)) continue;
            std::copy(z, z + nc, nxt); m.apply(t, nxt);
            if (!m.in_domain(nxt) || !m.same_sector(nxt)) continue;
            trie_walk(k.second, nxt, w * b, out, wout);
        }
    }
    double seg_weight(const int* z, const vector<int>& sq) const {
        int tmp[MAXC]; std::copy(z, z + nc, tmp); double w = 1;
        for (int t : sq) { cplx d = m.amp(t, tmp); w *= m.anorm.empty() ? std::abs(d) : m.bref(t, tmp, d); m.apply(t, tmp); }
        return w;
    }
    // does the segment have positive sampling weight on every hop, starting from z?
    bool seg_ok(const int* z, const vector<int>& sq) const {
        int tmp[MAXC]; std::copy(z, z + nc, tmp);
        for (int t : sq) {
            cplx d = m.amp(t, tmp); double b = m.anorm.empty() ? std::abs(d) : m.bref(t, tmp, d);
            if (!(b > 0)) return false;
            m.apply(t, tmp);
            if (!m.in_domain(tmp) || !m.same_sector(tmp)) return false;
        }
        return true;
    }
    struct CandList { vector<int> idx; vector<double> w; double S = 0; };
    mutable std::unordered_map<string, CandList> Ccache;
    double candidates(const int* z, vector<int>& out, vector<double>& wout) const {
        string key((size_t)nc * sizeof(int), '\0'); std::memcpy(&key[0], z, (size_t)nc * sizeof(int));
        auto it = Ccache.find(key);
        if (it == Ccache.end()) {
            CandList c; int zz[MAXC]; std::copy(z, z + nc, zz); trie_walk(0, zz, 1.0, c.idx, c.w);
            for (double x : c.w) c.S += x;
            if (Ccache.size() > 200000) Ccache.clear();
            it = Ccache.emplace(key, std::move(c)).first;
        }
        out = it->second.idx; wout = it->second.w; return it->second.S;
    }
    // Insert, with probability 1/2, a closed segment at a uniformly chosen position g, drawn from
    // the candidates at the state z_g with probability proportional to the product of its sampling
    // amplitudes; otherwise remove a segment of a uniformly chosen length starting at a uniformly
    // chosen position, if it is one of the sequences. Candidates and their weights depend only on
    // z_g, which a closed segment leaves unchanged, so the reverse probabilities are exact.
    void loop_move() {
        if (seqs.empty()) return;
        int q = word.size(); int nL = seq_lens.size(); vector<int> cand; vector<double> cw;
        if (U() < 0.5) {
            int g = Ri(q + 1); double S = candidates(&st[(size_t)g * nc], cand, cw);
            if (cand.empty() || !(S > 0)) { stats["loop_ins"].first++; return; }
            double x = U() * S; size_t j = 0; while (j + 1 < cand.size() && x >= cw[j]) { x -= cw[j]; j++; }
            const vector<int>& sq = seqs[cand[j]];
            vector<int> w2(word.begin(), word.begin() + g); w2.insert(w2.end(), sq.begin(), sq.end()); w2.insert(w2.end(), word.begin() + g, word.end());
            int q2 = w2.size();
            // forward: (1/(q+1)) cw[j]/S ; reverse removal: (1/(q2+1)) (1/nL)
            double logR = std::log((double)(q + 1)) + std::log(S / cw[j]) - std::log((double)(q2 + 1)) - std::log((double)nL);
            metro(root, w2, logR, "loop_ins");
        } else {
            int g = Ri(q + 1); int L = seq_lens[Ri(nL)];
            if (g + L > q) { stats["loop_del"].first++; return; }
            vector<int> seg(word.begin() + g, word.begin() + g + L);
            if (!seqset.count(seg)) { stats["loop_del"].first++; return; }
            const int* zg = &st[(size_t)g * nc];
            // the reverse insertion only proposes segments allowed at z_g (every hop of positive
            // sampling weight, in domain and sector); reject removal of any other segment so the
            // move stays reversible even if a spec's conserve lines do not match its Hamiltonian
            if (!seg_ok(zg, seg)) { stats["loop_del"].first++; return; }
            double S = candidates(zg, cand, cw); double ws = seg_weight(zg, seg);
            vector<int> w2(word.begin(), word.begin() + g); w2.insert(w2.end(), word.begin() + g + L, word.end());
            int q2 = w2.size();
            // forward: (1/(q+1)) (1/nL) ; reverse insertion: (1/(q2+1)) ws/S
            double logR = std::log((double)(q + 1)) + std::log((double)nL) - std::log((double)(q2 + 1)) + std::log(ws / S);
            metro(root, w2, logR, "loop_del");
        }
    }
    static double log_norderings(const vector<int>& cnt) {
        int s = 0; double l = 0; for (int c : cnt) { s += c; l -= std::lgamma(c + 1.0); } return l + std::lgamma(s + 1.0);
    }
    int count_windows(const vector<int>& w, int r, const vector<int>& tc, vector<int>* pos) const {
        int q = w.size(), N = 0;
        if (r == 0) { if (pos) for (int g = 0; g <= q; g++) pos->push_back(g); return q + 1; }
        vector<int> c(tc.size());
        for (int j = 0; j + r <= q; j++) {
            std::fill(c.begin(), c.end(), 0); bool ok = true;
            for (int k = 0; k < r && ok; k++) if (++c[w[j+k]] > tc[w[j+k]]) ok = false;
            if (ok) { N++; if (pos) pos->push_back(j); }
        }
        return N;
    }
    void subcycle_move() {
        if (templ.empty()) return;
        auto& s = stats["subcycle"];
        int a = Ri(templ.size()); const vector<int>& tc = templ[a]; const vector<int>& tci = templ[templ_inv[a]];
        int ell = 0; for (int c : tc) ell += c;
        int r = Ri(ell + 1);
        vector<int> pos; int N = count_windows(word, r, tc, &pos);
        if (N == 0) { s.first++; return; }
        int j = pos[Ri(pos.size())];
        vector<int> wc(tc.size(), 0); for (int k = 0; k < r; k++) wc[word[j+k]]++;
        vector<int> ins, Tbar(tc.size(), 0);
        for (size_t t = 0; t < tc.size(); t++) for (int k = 0; k < tc[t] - wc[t]; k++) { ins.push_back(m.labels[t].inv); Tbar[m.labels[t].inv]++; }
        std::shuffle(ins.begin(), ins.end(), rng);
        vector<int> w2(word.begin(), word.begin() + j);
        w2.insert(w2.end(), ins.begin(), ins.end()); w2.insert(w2.end(), word.begin() + j + r, word.end());
        int N2 = count_windows(w2, ell - r, tci, nullptr);
        double logR = std::log((double)N) + log_norderings(Tbar) - std::log((double)N2) - log_norderings(wc);
        metro(root, w2, logR, "subcycle");
    }
    void reroot_move() {
        int q = word.size(); if (q < 2) return;
        int k = 1 + Ri(q - 1);
        vector<int> r2(st.begin() + (size_t)k*nc, st.begin() + (size_t)(k+1)*nc);
        vector<int> w2(word.begin() + k, word.end()); w2.insert(w2.end(), word.begin(), word.begin() + k);
        metro(r2, w2, 0, "reroot");
    }
    bool same_state(int a, int b) const { for (int c = 0; c < nc; c++) if (st[(size_t)a*nc+c] != st[(size_t)b*nc+c]) return false; return true; }
    // Inner-loop reversal with a targeted proposal: choose a position a uniformly in 0..q, then b
    // uniformly among the other positions whose state equals z_a. The pair {a,b} is proposed with
    // probability 2/((q+1)(n-1)), n = multiplicity of z_a; reversal preserves the multiset of visited
    // states and the states at a and b, so the reverse proposal has the same probability.
    bool targeted_reversal = true;
    void reversal_move() {
        int q = word.size(); if (q < 2) return;
        int a = Ri(q + 1), b;
        if (targeted_reversal) {
            vector<int> P;
            for (int k = 0; k <= q; k++) if (k != a && same_state(a, k)) P.push_back(k);
            if (P.empty()) { stats["reversal"].first++; return; }
            b = P[Ri(P.size())];
        } else { b = Ri(q + 1); if (a == b) return; }
        if (a > b) std::swap(a, b);
        if (!same_state(a, b)) { stats["reversal"].first++; return; }
        if (a == 0 && b == q && q >= 2) { /* whole word: allowed */ }
        vector<int> w2 = word; for (int k = 0; k < b - a; k++) w2[a + k] = m.labels[word[b - 1 - k]].inv;
        metro(root, w2, 0, "reversal", true);
    }
    void exchange_move() {
        int q = word.size(); if (q < 2) return;
        vector<int> slots(q + 2); for (int i = 0; i < q + 2; i++) slots[i] = i;
        for (int i = 0; i < 4; i++) std::swap(slots[i], slots[i + Ri(q + 2 - i)]);
        vector<int> bars(slots.begin(), slots.begin() + 4); std::sort(bars.begin(), bars.end());
        int pA = bars[0], pS1 = bars[1]-bars[0], pB = bars[2]-bars[1]-1, pS2 = bars[3]-bars[2];
        int s1a = pA, s1b = pA + pS1, s2a = s1b + pB, s2b = s2a + pS2;
        bool opposite = U() < 0.5; auto& s = stats[opposite ? "exch_opp" : "exch_eq"];
        vector<int> A(word.begin(), word.begin()+s1a), S1(word.begin()+s1a, word.begin()+s1b),
                    Bm(word.begin()+s1b, word.begin()+s2a), S2(word.begin()+s2a, word.begin()+s2b), Cc(word.begin()+s2b, word.end());
        vector<int> w2;
        if (!opposite) {
            if (!(same_state(s1a, s2a) && same_state(s1b, s2b)) || S1 == S2) { s.first++; return; }
            w2 = A; w2.insert(w2.end(), S2.begin(), S2.end()); w2.insert(w2.end(), Bm.begin(), Bm.end());
            w2.insert(w2.end(), S1.begin(), S1.end()); w2.insert(w2.end(), Cc.begin(), Cc.end());
        } else {
            if (!(same_state(s1a, s2b) && same_state(s1b, s2a))) { s.first++; return; }
            auto inv = [&](const vector<int>& S) { vector<int> R; for (int k = S.size() - 1; k >= 0; k--) R.push_back(m.labels[S[k]].inv); return R; };
            vector<int> S2i = inv(S2), S1i = inv(S1);
            w2 = A; w2.insert(w2.end(), S2i.begin(), S2i.end()); w2.insert(w2.end(), Bm.begin(), Bm.end());
            w2.insert(w2.end(), S1i.begin(), S1i.end()); w2.insert(w2.end(), Cc.begin(), Cc.end());
        }
        metro(root, w2, 0, opposite ? "exch_opp" : "exch_eq", true);
    }
    void worm_move() {
        int M = m.labels.size();
        if (U() < 0.5) { vector<int> w2 = word; w2.push_back(Ri(M)); metro(root, w2, std::log((double)M), "worm_app"); }
        else {
            if (word.empty()) { stats["worm_ret"].first++; return; }
            vector<int> w2 = word; w2.pop_back(); metro(root, w2, -std::log((double)M), "worm_ret");
        }
    }
    // Optional local triangle update. Split a hop t into a,b with the same
    // displacement, or join adjacent hops. The endpoints stay fixed.
    bool use_bridge = false;
    struct Bridge { int a, b; double mass; };
    struct BridgeList { vector<Bridge> items; double sum = 0; };
    std::map<vector<int>,int> displacement_label;
    std::unordered_map<string,BridgeList> bridge_cache;
    void init_bridge() {
        for (int t = 0; t < (int)m.labels.size(); ++t) {
            vector<int> d(nc); m.apply(t,d.data());
            displacement_label.emplace(d,t);
        }
    }
    int compose(int a, int b) const {
        vector<int> d(nc); m.apply(a,d.data()); m.apply(b,d.data());
        auto it = displacement_label.find(d);
        return it == displacement_label.end() ? -1 : it->second;
    }
    const BridgeList& bridges(const int* z, int t) {
        string key(reinterpret_cast<const char*>(z), sizeof(int)*nc);
        key.append(reinterpret_cast<const char*>(&t),sizeof(t));
        auto it = bridge_cache.find(key);
        if (it != bridge_cache.end()) return it->second;
        if (bridge_cache.size() >= 8192) bridge_cache.clear();
        BridgeList& list = bridge_cache[key];
        for (int a=0; a<(int)m.labels.size(); ++a) {
            int b = compose(m.labels[a].inv,t);
            if (b < 0) continue;
            int mid[MAXC]; std::copy(z,z+nc,mid); m.apply(a,mid);
            if (!m.in_domain(mid) || !m.same_sector(mid)) continue;
            double wa = m.bref(a,z,m.amp(a,z)), wb = m.bref(b,mid,m.amp(b,mid));
            if (!(wa>0 && wb>0)) continue;
            double w = wa*wb;
            if (!(w>0) || !std::isfinite(list.sum+w))
                throw std::runtime_error("bridge proposal mass out of range");
            list.items.push_back({a,b,w}); list.sum += w;
        }
        return list;
    }
    void bridge_move() {
        int q = word.size();
        if (q<2) return;
        bool split = U()<0.5;
        if (!split && q<3) return;
        int j = Ri(split ? q : q-1);
        int t = split ? word[j] : compose(word[j],word[j+1]);
        if (t<0) return;
        const BridgeList& list = bridges(st.data()+(size_t)j*nc,t);
        if (list.items.empty()) return;
        // A q-hop split and the reverse (q+1)-hop join each have q choices
        // for j. Only the conditional intermediate-state probability remains.
        vector<int> w2=word;
        if (split) {
            double u=U()*list.sum;
            const Bridge* chosen=&list.items.back();
            for (const auto& e:list.items) if ((u-=e.mass)<0) { chosen=&e; break; }
            w2[j]=chosen->a; w2.insert(w2.begin()+j+1,chosen->b);
            metro(root,w2,std::log(list.sum)-std::log(chosen->mass),"bridge_split");
        } else {
            for (const auto& e:list.items) if (e.a==word[j] && e.b==word[j+1]) {
                w2[j]=t; w2.erase(w2.begin()+j+1);
                metro(root,w2,std::log(e.mass)-std::log(list.sum),"bridge_join");
                return;
            }
        }
    }
    #include "molecular_moves.hpp"
    void step() {
        vector<int> menu;
        if (!m.labels.empty()) menu = {8, 1, 2};                 // label moves need at least one off-diagonal label
        if (!m.canonical && m.cons.empty()) menu.push_back(0);   // single-component moves break most constraints
        if (use_root_exchange) menu.push_back(15);               // fixed fermion number or conserved quantities
        if (use_root_flip) menu.push_back(0);                    // single components allowed by the constraints
        if (m.molecular) {
            menu.push_back(13);
            if (!m.labels.empty()) menu.push_back(14);
        }
        if (menu.empty()) return;
        if (use_sub) menu.push_back(3);
        if (use_reroot) menu.push_back(4);
        if (use_rev) menu.push_back(5);
        if (use_exch) menu.push_back(6);
        if (use_worm) { menu.push_back(7); menu.push_back(7); }
        if (use_sep) menu.push_back(9);
        if (use_rot) menu.push_back(10);                         // fixed slot; null step on closed words
        if (use_loop) menu.push_back(11);
        if (use_bridge) menu.push_back(12);
        int mv = menu[Ri(menu.size())];
        if (mv == 10) { rotate_move(); return; }
        if (!is_closed() && mv != 7) return;
        switch (mv) {
            case 0: basis_comp(); break; case 8: basis_label(); break; case 1: swap_move(); break; case 2: if (m.molecular) molecular_pair(); else pair_move(); break;
            case 3: subcycle_move(); break; case 4: reroot_move(); break; case 5: reversal_move(); break;
            case 6: exchange_move(); break; case 7: if (m.molecular) molecular_worm(); else worm_move(); break; case 9: sep_pair_move(); break;
            case 11: loop_move(); break; case 12: bridge_move(); break;
            case 15: basis_exchange(); break;
            case 13: spin_swap(); break; case 14: xor_bridge(); break;
        }
    }
    // all minimal relations of length 3..tmax (multisets with zero total displacement and no
    // pair {t, tbar}); for tmax <= 4 this is exactly minimality.
    void make_templates(int tmax) {
        int M = m.labels.size(); vector<int> cur;
        std::function<void(int, vector<int>&)> rec = [&](int start, vector<int>& z) {
            int len = cur.size();
            if (len >= 3) {
                bool zero = true; for (int c = 0; c < nc; c++) if (z[c]) { zero = false; break; }
                if (zero) { vector<int> cnt(M, 0); for (int t : cur) cnt[t]++; templ.push_back(cnt); }
            }
            if (len == tmax) return;
            for (int t = start; t < M; t++) {
                bool pair = false; for (int u : cur) if (u == m.labels[t].inv) { pair = true; break; }
                if (pair) continue;
                vector<int> z2 = z; for (auto& d : m.labels[t].disp) z2[d.first] = m.comps[d.first].kind == 'B' ? z2[d.first] + d.second : m.norm(d.first, z2[d.first] + d.second);
                cur.push_back(t); rec(t, z2); cur.pop_back();
            }
        };
        vector<int> z(nc, 0); rec(0, z);
        for (auto& T : templ) {
            vector<int> Ti(M, 0); for (int t = 0; t < M; t++) Ti[m.labels[t].inv] += T[t];
            int j = std::find(templ.begin(), templ.end(), Ti) - templ.begin();
            if (j == (int)templ.size()) { fprintf(stderr, "template set not closed under inversion\n"); exit(1); }
            templ_inv.push_back(j);
        }
    }
};

// ---------------------------------------------------------------- label-parity analysis
// Pair, swap, root, reroot, reversal and exchange moves leave invariant, for every self-inverse
// label t (t = tbar), the parity of its count in the word, and for t != tbar the difference
// n_t - n_tbar. Starting from the empty word they therefore sample only closed walks whose parity
// vector is zero. When every label is self-inverse and every displaced component is binary
// (fermions, spin 1/2), closed walks exist with any parity vector p in ker V over GF(2), where V
// lists the label displacements; the sampler is ergodic only if the subcycle templates span ker V.
static int gf2_rank(vector<vector<uint64_t>> rows, int ncols) {
    int r = 0, W = (ncols + 63) / 64;
    for (int c = 0; c < ncols && r < (int)rows.size(); c++) {
        int w = c / 64; uint64_t bit = 1ULL << (c % 64); int piv = -1;
        for (int i = r; i < (int)rows.size(); i++) if (rows[i][w] & bit) { piv = i; break; }
        if (piv < 0) continue;
        std::swap(rows[r], rows[piv]);
        for (int i = 0; i < (int)rows.size(); i++) if (i != r && (rows[i][w] & bit)) for (int k = 0; k < W; k++) rows[i][k] ^= rows[r][k];
        r++;
    }
    return r;
}
struct ParityInfo { bool binary = false; int M = 0, kdim = -1, span = -1; };
static ParityInfo parity_info(const Model& m, const vector<vector<int>>& templ) {
    ParityInfo P; P.M = m.labels.size(); P.binary = true;
    for (int t = 0; t < P.M; t++) {
        if (m.labels[t].inv != t) P.binary = false;
        for (auto& d : m.labels[t].disp) { const Comp& K = m.comps[d.first]; if (!(K.kind == 'F' || (K.kind == 'S' && K.d == 2))) P.binary = false; }
    }
    if (!P.binary) return P;
    int Wc = (m.nc + 63) / 64; vector<vector<uint64_t>> V(P.M, vector<uint64_t>(Wc, 0));
    for (int t = 0; t < P.M; t++) for (auto& d : m.labels[t].disp) if (d.second & 1) V[t][d.first / 64] ^= 1ULL << (d.first % 64);
    P.kdim = P.M - gf2_rank(V, m.nc);
    int Wl = (P.M + 63) / 64; vector<vector<uint64_t>> T;
    for (auto& c : templ) { vector<uint64_t> row(Wl, 0); for (int t = 0; t < P.M; t++) if (c[t] & 1) row[t / 64] ^= 1ULL << (t % 64); T.push_back(row); }
    P.span = gf2_rank(T, P.M);
    return P;
}

// General closure relations. A word closes when sum_t n_t v_t = 0 in the component group
// (Z_2 for fermions, Z_d for spins, Z for bosons). Pair moves fix x_t = n_t - n_tbar for t != tbar
// and n_t mod 2 for t = tbar, so the walk classes are K / T, where K is the lattice of closing x
// and T is generated by 2 e_t for self-inverse t. Moves that insert template relations reach every
// class exactly when the templates together with T generate K. Lattices are kept in row echelon
// (Hermite) form over the integers.
typedef __int128 I128;
static I128 iabs128(I128 a) { return a < 0 ? -a : a; }
static void egcd(I128 a, I128 b, I128& g, I128& x, I128& y) {
    if (b == 0) { g = a; x = 1; y = 0; return; }
    I128 g1, x1, y1; egcd(b, a % b, g1, x1, y1); g = g1; x = y1; y = x1 - (a / b) * y1;
}
// insert v into the echelon basis B; returns true if the lattice grew
static bool hnf_insert(vector<vector<I128>>& B, vector<I128> v) {
    bool grew = false;
    while (true) {
        int l = -1; for (size_t i = 0; i < v.size(); i++) if (v[i] != 0) { l = i; break; }
        if (l < 0) return grew;
        int row = -1; size_t at = B.size();
        for (size_t r = 0; r < B.size(); r++) {
            int p = -1; for (size_t i = 0; i < B[r].size(); i++) if (B[r][i] != 0) { p = i; break; }
            if (p == l) { row = r; break; }
            if (p > l) { at = r; break; }
        }
        if (row < 0) { if (v[l] < 0) for (auto& x : v) x = -x; B.insert(B.begin() + at, v); return true; }
        vector<I128>& r = B[row]; I128 a = r[l], b = v[l], g, x, y; egcd(a, b, g, x, y);
        if (g < 0) { g = -g; x = -x; y = -y; }
        if (g != iabs128(a)) grew = true;
        vector<I128> r2(v.size()), v2(v.size());
        for (size_t i = 0; i < v.size(); i++) { r2[i] = x * r[i] + y * v[i]; v2[i] = (a / g) * v[i] - (b / g) * r[i]; }
        r = r2; v = v2;
    }
}
struct LatticeInfo { int rank_K = 0, missing = 0, added = 0, max_len = 0; };
static LatticeInfo complete_templates(const Model& m, vector<vector<int>>& templ, bool add) {
    LatticeInfo L; int M = m.labels.size();
    vector<int> coord(M), sgn(M); int nl = 0;
    for (int t = 0; t < M; t++) { int u = m.labels[t].inv; if (u >= t) { coord[t] = nl; sgn[t] = 1; if (u != t) { coord[u] = nl; sgn[u] = -1; } nl++; } }
    // rows: one per label coordinate and one per component modulus; columns: components, then label coordinates
    int W = m.nc + nl; vector<vector<I128>> B;
    for (int t = 0; t < M; t++) if (sgn[t] == 1) {
        vector<I128> v(W, 0); for (auto& d : m.labels[t].disp) v[d.first] += d.second; v[m.nc + coord[t]] = 1; hnf_insert(B, v);
    }
    for (int c = 0; c < m.nc; c++) {
        const Comp& K = m.comps[c]; int mod = K.kind == 'F' ? 2 : K.kind == 'S' ? K.d : 0;
        if (mod) { vector<I128> v(W, 0); v[c] = mod; hnf_insert(B, v); }
    }
    vector<vector<I128>> Kgen;
    for (auto& r : B) { bool z = true; for (int c = 0; c < m.nc; c++) if (r[c] != 0) z = false; if (z) Kgen.push_back(vector<I128>(r.begin() + m.nc, r.end())); }
    L.rank_K = Kgen.size();
    vector<vector<I128>> H;
    for (int t = 0; t < M; t++) if (m.labels[t].inv == t) { vector<I128> v(nl, 0); v[coord[t]] = 2; hnf_insert(H, v); }
    auto proj = [&](const vector<int>& cnt) { vector<I128> v(nl, 0); for (int t = 0; t < M; t++) v[coord[t]] += sgn[t] * cnt[t]; return v; };
    for (auto& c : templ) hnf_insert(H, proj(c));
    for (auto& g : Kgen) {
        vector<vector<I128>> H2 = H;
        if (!hnf_insert(H2, g)) continue;
        L.missing++;
        if (!add) continue;
        H = H2;
        vector<int> cnt(M, 0), cinv(M, 0);
        for (int t = 0; t < M; t++) if (sgn[t] == 1) {
            long long x = (long long)g[coord[t]]; int u = m.labels[t].inv;
            if (u == t) x = ((x % 2) + 2) % 2;
            if (x > 0) cnt[t] += x; else if (x < 0) cnt[u] += -x;
        }
        for (int t = 0; t < M; t++) cinv[m.labels[t].inv] += cnt[t];
        int len = 0; for (int x : cnt) len += x; L.max_len = std::max(L.max_len, len);
        templ.push_back(cnt); if (cinv != cnt) templ.push_back(cinv);
        L.added++;
    }
    return L;
}

// ---------------------------------------------------------------- driver
static double argd(int argc, char** argv, const char* k, double def) { for (int i = 1; i + 1 < argc; i++) if (string(argv[i]) == k) return atof(argv[i+1]); return def; }
static string args(int argc, char** argv, const char* k, const char* def) { for (int i = 1; i + 1 < argc; i++) if (string(argv[i]) == k) return argv[i+1]; return def; }

#include "insertion_v20.hpp"

// Time bins may still be correlated. For a smooth statistic, ordered
// leave-one-out estimates are proportional (after centering) to the bin
// influences. Estimate the variance multiplier with Geyer's initial monotone
// sequence of paired autocovariances. Keep the independent-bin floor and
// require a resolved positive first lag before inflating an error. Very few
// bins, or a chain stuck in one sector, still require independent runs.
inline double bin_error_factor(const double* x, int n) {
    if (n < 16) return 1.0;
    double mean = 0;
    for (int i = 0; i < n; ++i) mean += x[i] - x[0];
    mean = x[0] + mean / n;
    auto cov = [&](int lag) {
        double c = 0;
        for (int i = lag; i < n; ++i) c += (x[i] - mean) * (x[i-lag] - mean);
        return c;
    };
    const double c0 = cov(0), c1 = cov(1);
    if (!(c0 > 0 && c1 > 1.96 * c0 / std::sqrt(double(n)))) return 1.0;
    double pair = c0 + c1, sum = pair;
    for (int lag = 2; lag + 1 <= n / 4; lag += 2) {
        const double next = cov(lag) + cov(lag + 1);
        if (next <= 0) break;
        if (next < pair) pair = next;
        sum += pair;
    }
    return std::sqrt(2 * sum / c0 - 1);
}

#include "closed_observable.hpp"

int main(int argc, char** argv) try {
    Model m; m.load(args(argc, argv, "--spec", "model.spec"));
    double beta = argd(argc, argv, "--beta", 1);
    long therm = (long)argd(argc, argv, "--therm", 1e4), prod = (long)argd(argc, argv, "--sweeps", 1e5);
    int nbins = (int)argd(argc, argv, "--bins", 100);
    unsigned long seed = (unsigned long)argd(argc, argv, "--seed", 1);
    if (!(beta>0 && std::isfinite(beta)) || therm<0 || nbins<2 || prod<nbins || prod%nbins) {
        fprintf(stderr,"Require beta > 0, therm >= 0 and an integral number of sweeps per bin, bins >= 2\n");
        return 1;
    }
    bool mol=argd(argc,argv,"--molecular",0)>0;
    if (mol) {
        if (argd(argc,argv,"--worm",1)<=0 || argd(argc,argv,"--loop",0)>0 ||
            argd(argc,argv,"--sub",0)>0 || argd(argc,argv,"--zero_rel",0)!=0 ||
            argd(argc,argv,"--frel",0)!=0 || argd(argc,argv,"--fabs",0)!=0)
            throw std::runtime_error("molecular mode requires worm, no templates, physical weights and zero_rel=0");
        m.compile_molecule();
    }
    Sampler S(m, beta, seed);
    const double coupling=argd(argc,argv,"--lambda",1.);
    const double lower=argd(argc,argv,"--ratio_to",-1.);
    const bool ladder=lower!=-1.;
    if (!(coupling>0 && coupling<=1) || (ladder && !(0<=lower && lower<coupling)))
        throw std::runtime_error("need 0 <= ratio_to < lambda <= 1");
    if (ladder || coupling!=1.) {
        if (argd(argc,argv,"--frel",0)!=0 || argd(argc,argv,"--fabs",0)!=0)
            throw std::runtime_error("the coupling ladder requires physical weights");
        S.log_lambda=std::log(coupling);
        printf("COUPLING lambda=%.17g ratio_to=%.17g\n",coupling,lower);
    }
    if (mol) S.init_molecular(argd(argc,argv,"--weighted",1)>0);
    int sub_arg = (int)argd(argc, argv, "--sub", mol ? 0 : -1);   // -1: automatic (on when odd-parity relations exist)
    S.use_nonlocal = argd(argc, argv, "--nonlocal", 0) > 0;
    // --nonlocal 1 enables all three; --reroot/--reversal/--exchange override individually
    S.use_reroot = argd(argc, argv, "--reroot", mol || S.use_nonlocal) > 0;
    S.use_rev = argd(argc, argv, "--reversal", S.use_nonlocal) > 0;
    S.use_exch = argd(argc, argv, "--exchange", S.use_nonlocal) > 0;
    const bool constrained = !mol && (m.canonical || !m.cons.empty());
    if (constrained && argd(argc, argv, "--root_exchange", 1) > 0) {
        bool other = false; for (auto& c : m.comps) other |= c.kind != 'F';
        S.use_root_exchange = true; S.use_root_flip = other || !m.canonical;
    }
    S.targeted_reversal = argd(argc, argv, "--targeted", 1) > 0;
    S.use_worm = argd(argc, argv, "--worm", mol) > 0 && !m.labels.empty();
    S.mu = argd(argc, argv, "--mu", 1.0);
    S.kappa = argd(argc,argv,"--kappa",mol ? .35 : 1.);
    if (!(S.mu>0 && std::isfinite(S.mu) && S.kappa>0 && std::isfinite(S.kappa)) || (!mol && S.kappa!=1))
        throw std::runtime_error("positive finite mu and kappa required, kappa only in molecular mode");
    S.use_sep = argd(argc, argv, "--seppair", 0) > 0; S.use_rot = argd(argc, argv, "--rotate", 0) > 0;
    int tmax = (int)argd(argc, argv, "--tmax", 4);
    ParityInfo PI;
    {
        // keep the template enumeration affordable: about C(M + tmax - 1, tmax) multisets are visited
        auto ncomb = [](double M, int k) { double c = 1; for (int i = 0; i < k; i++) c *= (M + i) / (i + 1); return c; };
        PI = parity_info(m, {});
        bool want = !mol && (sub_arg > 0 || (sub_arg < 0 && (!PI.binary || PI.kdim > 0)));
        if (want) {
            int te = tmax;
            if (sub_arg < 0) while (te > 3 && ncomb(m.labels.size(), te) > 5e7) te--;
            S.make_templates(te); tmax = te;
            PI = parity_info(m, S.templ);
        }
        if (!want && sub_arg < 0) S.templ.clear();
    }
    // exact check over the full component group; when subcycle moves are allowed, add generators
    // of any closure relations the enumerated templates miss
    LatticeInfo LI = mol ? LatticeInfo{} : complete_templates(m, S.templ, sub_arg != 0);
    if (sub_arg != 0 && LI.added) {
        S.templ_inv.clear();
        int M = m.labels.size();
        for (auto& T : S.templ) {
            vector<int> Ti(M, 0); for (int t = 0; t < M; t++) Ti[m.labels[t].inv] += T[t];
            S.templ_inv.push_back(std::find(S.templ.begin(), S.templ.end(), Ti) - S.templ.begin());
        }
        if (PI.binary) PI = parity_info(m, S.templ);
    }
    S.use_sub = sub_arg > 0 || (sub_arg < 0 && !S.templ.empty());
    S.cheap_root = argd(argc, argv, "--cheap_root", 1) > 0; m.prepare_shift_tables();
    m.use_cache_gate = argd(argc, argv, "--cache_gate", 1) > 0;
    S.reuse_walk = argd(argc, argv, "--reuse", 1) > 0; S.walk_check = argd(argc, argv, "--walk_check", 0) > 0;
    S.use_dds = argd(argc, argv, "--dds", 0) > 0; S.use_kfast = argd(argc, argv, "--kfast", 0) > 0 || S.use_dds; S.dds_check = argd(argc, argv, "--dds_check", 0) > 0;
    S.dds_tol = argd(argc, argv, "--dds_tol", 1e-10);
    {   int loop_arg = (int)argd(argc, argv, "--loop", -1);       // -1: on whenever subcycle moves are on
        S.use_loop = loop_arg > 0 || (loop_arg < 0 && S.use_sub);
        if (S.use_loop) S.make_seqs();
        if (S.use_loop && S.seqs.empty()) S.use_loop = false; }
    if (sub_arg == 0) S.templ.clear();
    m.zero_rel = argd(argc, argv, "--zero_rel", 0);
    // reference tables
    m.frel = argd(argc, argv, "--frel", 0); m.fabs_ = argd(argc, argv, "--fabs", 0);
    m.fill_holes = argd(argc, argv, "--fill", 1) > 0;
    {
        string bt = args(argc, argv, "--boost_tags", "all");
        m.boosted.assign(m.labels.size(), 0);
        for (size_t t = 0; t < m.labels.size(); t++) {
            if (bt == "all") { m.boosted[t] = 1; continue; }
            std::stringstream ss(bt); string tok;
            while (std::getline(ss, tok, ',')) if (tok == m.tags[m.labels[t].tag]) m.boosted[t] = 1;
        }
        std::mt19937_64 rn(seed ^ 0x9e3779b97f4a7c15ULL);
        m.estimate_norms(rn, mol ? "bound" : args(argc, argv, "--anorm", "sample"), (int)argd(argc, argv, "--anorm_trials", 20000));
        // a boosted label and its inverse must be boosted together
        for (size_t t = 0; t < m.labels.size(); t++) if (m.boosted[t] || m.boosted[m.labels[t].inv]) m.boosted[t] = m.boosted[m.labels[t].inv] = 1;
        { auto e = S.eval(S.root, S.word); S.adopt(e); S.ds_stale = true; S.Esorted.clear(); }
        long nb = 0; for (char c : m.boosted) nb += c;
        printf("reference frel=%g fabs=%g fill=%d boost_tags=%s boosted_labels=%ld of %zu anorm=%s\n",
               m.frel, m.fabs_, (int)m.fill_holes, bt.c_str(), nb, m.labels.size(), mol ? "bound" : args(argc, argv, "--anorm", "sample").c_str());
    }
    int trials=mol ? std::clamp(500000/std::max(1,(int)m.labels.size()),16,2000) : 2000;
    if (mol) printf("MOLECULAR trace=full_fixed_Nalpha_Nbeta kappa=%g weighted=%d test_states=%d lattice=skipped\n",
                    S.kappa,int(argd(argc,argv,"--weighted",1)>0),trials);
    long bad = m.selftest(S.rng, trials);
    printf("spec=%s comps=%d labels=%zu diag_strings=%zu templates=%zu selftest_failures=%ld\n",
           args(argc, argv, "--spec", "").c_str(), m.nc, m.labels.size(), m.diag.size(), S.templ.size(), bad);
    if (bad) return 1;
    printf("ERGODICITY binary_labels=%d parity_kernel_dim=%d template_span=%d sub=%d tmax=%d relation_rank=%d "
           "missed_by_tmax=%d added_templates=%d longest_added=%d\n",
           (int)PI.binary, PI.kdim, PI.span, (int)S.use_sub, tmax, LI.rank_K, LI.missing, LI.added, LI.max_len);
    S.use_bridge = argd(argc, argv, "--bridge", 0) > 0;
    if (S.use_bridge) { S.init_bridge(); printf("BRIDGE split/join enabled\n"); }
    // Only pair-preserving menus imply an exact parity restriction.
    const bool pairs_only = !S.use_worm && !S.use_bridge && !S.use_loop;
    vector<string> warnings;
    if (pairs_only && PI.binary && PI.kdim > 0 && !S.use_sub)
        warnings.push_back("subcycle moves are off: closed walks with odd label-count parities are never sampled; "
                           "results refer to the even-parity ensemble, not the full trace (use --sub 1)");
    else if (pairs_only && PI.binary && S.use_sub && PI.span < PI.kdim)
        warnings.push_back("subcycle templates span " + std::to_string(PI.span) + " of " + std::to_string(PI.kdim) +
                           " parity relations: some parity classes are unreachable (increase --tmax)");
    if (pairs_only && !PI.binary && sub_arg == 0 && LI.missing)
        warnings.push_back("subcycle moves are off, but " + std::to_string(LI.missing) + " generator(s) of the closure relations "
                           "are not reachable by pair moves; results refer to a restricted ensemble (use --sub 1)");
    if (S.use_bridge && !S.use_worm && !S.use_sub)
        warnings.push_back("bridge moves alone do not guarantee coverage of all closure relations");
    if (constrained && !S.use_root_exchange)
        warnings.push_back("root exchanges are off: the trace is restricted to the states that the transitions of the "
                           "Hamiltonian connect to the initial state");
    else if (constrained && !m.root_moves_cover_sector())
        warnings.push_back("the states with the prescribed conserved quantities may not all be connected by flips and "
                           "exchanges of single modes; compare runs with different initial states");
    if (!S.use_worm && !m.labels.empty())
        warnings.push_back("open walks are off: the closed updates need not reach every closed walk of this Hamiltonian, "
                           "even if all fundamental cycles are included; compare with --worm 1");
    for (auto& w : warnings) printf("WARNING %s\n", w.c_str());
    Insertion insertion;
    const string inputO=args(argc,argv,"--insert","");
    if (!inputO.empty()) {
        if ((!S.use_worm && !m.labels.empty()) || m.frel!=0 || m.fabs_!=0 ||
            m.zero_rel!=0 || coupling!=1. || ladder)
            throw std::runtime_error("use --worm 1 and physical weights for --insert");
        insertion.load(inputO,m);
    }
    ClosedObservable closedobs;
    const string closedO=args(argc,argv,"--closed_obs","");
    if (!closedO.empty()) {
        if (mol || m.frel!=0 || m.fabs_!=0 || m.zero_rel!=0 || coupling!=1. || ladder)
            throw std::runtime_error("--closed_obs requires the general mode and physical weights");
        closedobs.load(closedO,m);
    }
    // fixed number of steps per sweep, set during thermalization
    double qsum = 0; long qn = 0;
    for (long s = 0; s < therm; s++) {
        for (long k = (long)S.word.size() + S.nc + 1; k > 0; k--) S.step();
        S.refresh();
        if (s >= therm / 2) { qsum += S.word.size(); qn++; }
    }
    long nsteps = (long)std::lround(qsum / std::max(1L, qn)) + S.nc + 1;
    if (argd(argc, argv, "--steps", 0) > 0) nsteps = (long)argd(argc, argv, "--steps", 0);
    // observables: 0 Re ph, 1 Im ph, 2 E, 3 q, then per tag n_tag, then obs root, obs weighted,
    // then the indicator of the empty word (q = 0), used for partition-function ratios
    int T = m.tags.size(), NO = m.obs.size(), IQ0 = 4 + T + 2 * NO, NV = IQ0 + 1 + 2*ladder;
    // --omega 0 skips the omega-weighted diagonal estimators (cost O(q x obs strings) per measurement)
    bool use_omega = argd(argc, argv, "--omega", 1) > 0;
    bool omega_check = argd(argc, argv, "--omega_check", 0) > 0; long omega_check_fail = 0;
    vector<double> lam, oms; DirScratch dirW;
    // --dump_roots 1 prints every distinct root state seen at a closed measurement (debugging)
    bool dump_roots = argd(argc, argv, "--dump_roots", 0) > 0; std::set<vector<int>> roots_seen;
    long qmax = 0; auto t0 = std::chrono::steady_clock::now(); std::clock_t c0 = std::clock();
    // Compare root variation to the support actually seen along each walk.
    vector<long> root_changes(NO), interior_changes(NO);
    vector<double> last_root(NO);
    long supported = 0;
    long per = prod / nbins; vector<vector<double>> bins; vector<long> closed_counts; long nmeas = 0, nsweep = 0;
    vector<double> Eser; double rsum = 0, r2sum = 0; long rnz = 0, rcount = 0;
    long nodd = 0; std::set<vector<uint64_t>> pclasses; int Wl = ((int)m.labels.size() + 63) / 64;
    for (int b = 0; b < nbins; b++) {
        vector<double> sum(NV, 0); long cnt = 0;
        for (long s = 0; s < per; s++) {
            for (long k = nsteps; k > 0; k--) S.step();
            S.refresh();
            nsweep++; qmax = std::max(qmax, (long)S.word.size());
            if (!inputO.empty()) insertion.visit(m,S);
            if (!S.is_closed()) continue;
            if (dump_roots) roots_seen.insert(S.root);
            if (PI.binary && PI.kdim > 0) {
                vector<uint64_t> pv(Wl, 0); for (int t : S.word) pv[t / 64] ^= 1ULL << (t % 64);
                bool odd = false; for (auto x : pv) if (x) odd = true;
                nodd += odd; if (pclasses.size() < 4096) pclasses.insert(pv);
            }
            int q = S.word.size(); cplx Rc = S.R; double p = Rc.real();
            rsum += p; r2sum += std::norm(Rc); if (std::abs(Rc) > 0) rnz++; rcount++;
            double lf0 = S.ldd, Eest = S.En[0];   // S.ldd = log|K(S.En)| of the current walk
            if (q > 0) Eest = S.En[0] - std::exp(S.ldd_without_first() - lf0);
            vector<double> v(NV, 0); v[0] = p; v[1] = Rc.imag(); v[2] = p * Eest; v[3] = p * q;
            for (int t : S.word) v[4 + m.labels[t].tag] += p;
            if (!closedO.empty()) closedobs.visit(m,S,beta);
            // omega-weighted diagonal estimators: sum_k w_k O(z_k), w_k = -f[E, E_k] / (beta f[E]), all
            // observables in one directional-derivative pass (edd.h log_dd_dirs), (1 + NO) series
            // passes instead of q + 1 full divided differences
            if (use_omega && NO > 0) {
                lam.resize((size_t)NO * (q + 1));
                for (int o = 0; o < NO; o++) for (int k = 0; k <= q; k++) lam[(size_t)o * (q + 1) + k] = m.obsval(o, &S.st[(size_t)k*S.nc]);
                oms.resize(NO); log_dd_dirs(S.En.data(), q + 1, beta, lam.data(), NO, oms.data(), dirW);
                if (omega_check) {   // --omega_check 1: compare with the explicit sum over k
                    for (int o = 0; o < NO; o++) {
                        double a = 0;
                        for (int k = 0; k <= q; k++) { vector<double> E2 = S.En; E2.push_back(S.En[k]); a += std::exp(log_edd(E2, beta) - lf0) / beta * lam[(size_t)o * (q + 1) + k]; }
                        if (std::fabs(a - oms[o]) > 1e-9 * std::max(1.0, std::fabs(a))) omega_check_fail++;
                    }
                }
            }
            for (int o = 0; o < NO; o++) {
                double o0 = m.obsval(o, &S.st[0]);
                v[4 + T + o] = p * o0;
                double a = use_omega ? oms[o] : o0;   // without --omega the weighted column repeats the root estimator
                v[4 + T + NO + o] = p * a;
                if (p != 0) {
                    if (supported && o0 != last_root[o]) ++root_changes[o];
                    if (std::fabs(a-o0) > 1e-11*std::max(1.0,std::fabs(o0))) ++interior_changes[o];
                    last_root[o] = o0;
                }
            }
            v[IQ0] = (q == 0) ? 1.0 : 0.0;
            if (ladder) {
                double r=q==0 ? 1.0 : std::pow(lower/coupling,q);
                v[IQ0+1]=r; v[IQ0+2]=r*r;
            }
            for (int i = 0; i < NV; i++) sum[i] += v[i];
            if (p != 0) ++supported;
            cnt++; Eser.push_back(Eest);
        }
        // Preserve raw sums; all closed visits have equal weight.
        if (!inputO.empty()) insertion.report(b,per);
        if (!closedO.empty()) closedobs.report(b,cnt,argd(argc,argv,"--rawbins",0)>0);
        closed_counts.push_back(cnt);
        if (argd(argc, argv, "--rawbins", 0) > 0) {
            printf("RAW_BIN %d %ld", b, cnt); for (double v : sum) printf(" %.17g", v); printf("\n");
        }
        bins.push_back(sum); nmeas += cnt;
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double cpusecs = double(std::clock() - c0) / CLOCKS_PER_SEC;
    int Bn = bins.size();
    auto stat = [&](auto f) {
        if (Bn < 2 || nmeas == 0) throw std::runtime_error("Need at least two bins and closed measurements");
        for (long c : closed_counts) if (nmeas == c) throw std::runtime_error("Jackknife needs closed visits in more than one bin");
        vector<double> tot(NV, 0); for (auto& b : bins) for (int i = 0; i < NV; i++) tot[i] += b[i];
        vector<double> full(NV); for (int i = 0; i < NV; i++) full[i] = tot[i] / nmeas;
        double est = f(full); vector<double> jk(Bn); double mj = 0, m2 = 0;
        for (int b = 0; b < Bn; b++) { vector<double> x(NV); for (int i = 0; i < NV; i++) x[i] = (tot[i] - bins[b][i]) / (nmeas - closed_counts[b]); jk[b] = f(x); mj += jk[b]; }
        mj /= Bn; for (double x : jk) m2 += (x - mj) * (x - mj);
        return std::make_pair(est, std::sqrt(m2 * (Bn - 1) / Bn) * bin_error_factor(jk.data(), Bn));
    };
    if (mol && (nmeas < 100 || std::count_if(closed_counts.begin(),closed_counts.end(),
            [](long c){return c>0;}) < (nbins+1)/2))
        printf("WARNING too few closed visits or populated bins for reliable molecular estimates\n");
    auto sre = stat([](const vector<double>& x) { return x[0]; });
    auto sim = stat([](const vector<double>& x) { return x[1]; });
    printf("beta=%g sub=%d reroot=%d reversal=%d exchange=%d worm=%d mu=%g seppair=%d rotate=%d seed=%lu\n", beta, (int)S.use_sub, (int)S.use_reroot, (int)S.use_rev, (int)S.use_exch, (int)S.use_worm, S.mu, (int)S.use_sep, (int)S.use_rot, seed);
    printf("PHASE re %.12g %.12g im %.12g %.12g\n", sre.first, sre.second, sim.first, sim.second);
    if (std::abs(sre.first)<=5*sre.second || sre.first<=0)
        printf("WARNING sign unresolved at five bin standard errors; ratios may be unstable\n");
    if (ladder) {
        auto r=stat([&](const vector<double>& x){return x[IQ0+1];});
        auto r2=stat([&](const vector<double>& x){return x[IQ0+2];});
        double overlap=r2.first>0 ? r.first*r.first/r2.first : 0;
        printf("LADDER ratio %.17g stderr %.9g overlap %.9g visits %ld\n",r.first,r.second,overlap,nmeas);
        if (overlap*nmeas<100 || r.first<=5*r.second)
            printf("WARNING insufficient overlap for the coupling ratio\n");
    }
    // Partition-function ratios. A closed walk with an empty word has weight exp(-beta E_z) in both
    // the physical and the sampled measure, so the fraction f0 of closed measurements with q = 0
    // equals Z_D / Z_B, where Z_D = sum_z exp(-beta E_z) over the traced space and Z_B is the
    // sampled (reference) partition function. Hence Z / Z_D = <Re R> / f0 and Z_B / Z_D = 1 / f0
    // (Z_B = Z_abs = sum |W| for the physical reference). f0 decays exponentially at low
    // temperature, which bounds where these estimates are useful.
    {
        auto f0 = stat([&](const vector<double>& x) { return x[IQ0]; });
        auto lz = stat([&](const vector<double>& x) { return x[0] > 0 && x[IQ0] > 0 ? std::log(x[0] / x[IQ0]) : std::nan(""); });
        auto lb = stat([&](const vector<double>& x) { return x[IQ0] > 0 ? -std::log(x[IQ0]) : std::nan(""); });
        printf("ZRATIO f0 %.8g %.3g lnZ_over_ZD %.8g %.3g lnZB_over_ZD %.8g %.3g\n",
               f0.first, f0.second, lz.first, lz.second, lb.first, lb.second);
        if (f0.first * nmeas < 100)
            printf("WARNING fewer than 100 closed measurements had q = 0; ZRATIO is unreliable at this beta\n");
    }
    // overlap diagnostics of the correction factor over closed measurements
    printf("REWEIGHT mean_ReR %.6g nonzero_frac %.6f ess_frac %.6f\n", rsum / std::max(1L, rcount),
           (double)rnz / std::max(1L, rcount), r2sum > 0 ? rsum * rsum / (r2sum * rcount) : 0.0);
    if (PI.binary && PI.kdim > 0) {
        printf("PARITY odd_frac %.6f classes_seen %zu of %s\n", (double)nodd / std::max(1L, rcount), pclasses.size(),
               PI.kdim < 60 ? std::to_string(1ULL << PI.kdim).c_str() : "2^k");
        if (nodd == 0) printf("WARNING no closed walk with odd label-count parity was sampled; unless those walks have zero weight, "
                              "the estimates are restricted to the even-parity ensemble\n");
    }
    for (auto& e : S.stats) if ((e.first == "subcycle" && S.use_sub) || ((e.first == "loop_ins" || e.first == "loop_del") && S.use_loop))
        printf("MOVES %s proposed %ld accepted %ld\n", e.first.c_str(), e.second.first, e.second.second);
    if (S.use_loop) printf("LOOP sequences %zu lengths %zu\n", S.seqs.size(), S.seq_lens.size());
    if (mol && (sre.first==0 || !std::isfinite(sre.first))) {
        fprintf(stderr,"Undefined signed observables: zero or nonfinite sign\n");
        return 1;
    }
    printf("RESULT");
    vector<std::pair<string, double>> errs;
    auto pr = [&](const string& nm, int i, double fac) {
        auto r = stat([&](const vector<double>& x) { return fac * x[i] / x[0]; });
        printf(" %s %.12g %.12g", nm.c_str(), r.first, r.second);
        errs.push_back({nm, r.second});
    };
    pr("E", 2, 1); pr("q", 3, 1);
    for (int t = 0; t < T; t++) if (m.offtag[t]) pr("H_" + m.tags[t], 4 + t, -1.0 / beta);
    for (int o = 0; o < NO; o++) { pr(m.obs_names[o] + "_root", 4 + T + o, 1); pr(m.obs_names[o], 4 + T + NO + o, 1); }
    printf("\n");
    if (!closedO.empty()) closedobs.result(bins);
    for (int o=0; o<NO; ++o) {
        if (argd(argc,argv,"--root_stats",0)>0)
            printf("ROOT_STATS %s changes %ld weighted_differences %ld supported %ld\n",
                   m.obs_names[o].c_str(),root_changes[o],interior_changes[o],supported);
        if (!root_changes[o] && interior_changes[o])
            printf("WARNING %s_root stayed constant despite variation along the walk. Its error is unresolved. Try --reroot 1 and independent chains.\n",m.obs_names[o].c_str());
    }
    // cost of each estimate: squared error times CPU time (lower is better, independent of run length)
    printf("COST");
    for (auto& e : errs) printf(" %s %.6g", e.first.c_str(), e.second * e.second * cpusecs);
    printf("\n");
    double tau = 0;
    { int Nn = Eser.size(); double mu_ = 0; for (double x : Eser) mu_ += x; mu_ /= Nn;
      double var = 0; for (double x : Eser) var += (x - mu_) * (x - mu_); var /= Nn;
      int bs = std::max(1, Nn / 50), nb = Nn / bs; double vb = 0;
      for (int b = 0; b < nb; b++) { double s = 0; for (int i = 0; i < bs; i++) s += Eser[b*bs+i]; s /= bs; vb += (s - mu_) * (s - mu_); }
      vb /= nb; tau = 0.5 * vb * bs / var; }
    if (omega_check) printf("OMEGA_CHECK failures %ld\n", omega_check_fail);
    printf("ROOT hops_kept %.4f\n", S.n_root_hops ? (double)S.n_root_hops_kept / S.n_root_hops : 0.0);
    printf("WALK hops_reused %.4f cache_off_windows E %d amp %d%s\n", S.n_hops ? (double)S.n_hops_reused / S.n_hops : 0.0, m.Egate.off_windows, m.Agate.off_windows,
           S.walk_check ? (" check_failures " + std::to_string(S.walk_check_fail)).c_str() : "");
    printf("KERNEL same %ld shift %ld incremental %ld full %ld builds %ld inaccurate %ld uncovered %ld%s\n", S.n_same, S.n_shift, S.n_inc, S.n_full, S.n_build, S.n_inacc, S.n_cover,
           S.dds_check ? (" check_failures " + std::to_string(S.dds_check_fail)).c_str() : "");
    printf("steps_per_sweep %ld closed_frac %.4f ms_per_sweep %.4f tau_int_E %.2f weight_check_fail %ld cpu_ms_per_sweep %.4f q_max %ld\n",
           nsteps, (double)nmeas / nsweep, 1e3 * secs / nsweep, tau, S.weight_check_fail, 1e3 * cpusecs / nsweep, qmax);
    if (dump_roots) { printf("ROOTS %zu\n", roots_seen.size()); for (auto& r : roots_seen) { printf("ROOT"); for (int x : r) printf(" %d", x); printf("\n"); } }
    for (auto& kv : S.stats) printf("  acc %-9s %ld/%ld = %.3f\n", kv.first.c_str(), kv.second.second, kv.second.first,
                                    kv.second.first ? (double)kv.second.second / kv.second.first : 0.0);
    return (S.weight_check_fail || S.walk_check_fail || S.dds_check_fail || omega_check_fail) ? 2 : 0;
} catch (const std::exception& e) {
    fprintf(stderr,"bpmr_gen: %s\n",e.what());
    return 1;
}
