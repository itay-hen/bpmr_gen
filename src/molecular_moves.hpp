// Included inside Sampler. No closure-template enumeration or dense label
// lattice. All draws have positive probability, including rare excitations.
struct Labels {
    vector<double> cdf;
    void build(vector<double> mass) {
        double sum=0;
        for (double x:mass) sum+=x;
        if (!std::isfinite(sum)) throw std::runtime_error("invalid proposal masses");
        double cumulative=0;
        for (double x:mass) {
            cumulative += sum>0 ? .95*(x/sum)+.05/mass.size() : 1./mass.size();
            cdf.push_back(cumulative);
        }
        cdf.back()=1;
    }
    int draw(double u) const {
        return std::upper_bound(cdf.begin(),cdf.end(),u)-cdf.begin();
    }
    double p(int t) const { return cdf[t] - (t ? cdf[t-1] : 0); }
} single, paired;
vector<uint64_t> masks;
std::unordered_map<uint64_t,int> which;
int label_for(uint64_t mask) const {
    auto i=which.find(mask);
    return i==which.end() ? -1 : i->second;
}
void init_molecular(bool weighted) {
    const int M=m.labels.size();
    vector<double> a(M,0), b(M,0);
    // Estimate RMS over a fixed reproducible set of determinants, independent
    // of the chain and its history. These numbers affect proposals only.
    std::mt19937_64 gen(72823);
    vector<uint64_t> samples;
    for (int i=0; i<64; ++i) samples.push_back(gen());
    for (int t=0; t<M; ++t) {
        uint64_t mask=0;
        for (auto d:m.labels[t].disp) mask |= 1ULL<<d.first;
        masks.push_back(mask); which.emplace(mask,t);
        if (weighted) {
            for (auto z:samples) b[t]+=std::norm(m.bits_amp(t,z));
            a[t]=std::sqrt(b[t]);
        }
    }
    single.build(a); paired.build(b);
}
// Uniform occupied-vacant swaps of a chosen spin are symmetric. With q=0
// they connect the whole fixed-(N_alpha,N_beta) basis, across point groups.
void spin_swap() {
    int occ[32], vac[32], no=0, nv=0;
    for (int i=Ri(2);i<nc;i+=2) {
        if (root[i]) occ[no++]=i; else vac[nv++]=i;
    }
    if (!no || !nv) return;
    vector<int> r=root;
    int i=occ[Ri(no)], j=vac[Ri(nv)];
    std::swap(r[i],r[j]);
    metro(r,word,0,"spin_swap");
}
void molecular_pair() {
    const int q=word.size();
    vector<int> w=word;
    if (U()<.5) {
        int t=paired.draw(U()), g=Ri(q+1);
        w.insert(w.begin()+g,{t,t});
        metro(root,w,-std::log(paired.p(t)),"pair_ins");
    } else {
        if (q<2) return;
        int j=Ri(q-1), t=w[j];
        if (w[j+1]!=t) return;
        w.erase(w.begin()+j,w.begin()+j+2);
        metro(root,w,std::log(paired.p(t)),"pair_del");
    }
}
// A single trial split through an intermediate determinant. Each ordering
// uses its own first label. Failed XOR lookup or forbidden hop is a null step.
void xor_bridge() {
    int q=word.size();
    if (q<2) return;
    vector<int> w=word;
    if (U()<.5) {
        int j=Ri(q), a=single.draw(U()), b=label_for(masks[w[j]]^masks[a]);
        if (b<0) return;
        w[j]=a; w.insert(w.begin()+j+1,b);
        metro(root,w,-std::log(single.p(a)),"xor_split");
    } else {
        if (q<3) return;
        int j=Ri(q-1), a=w[j], t=label_for(masks[a]^masks[w[j+1]]);
        if (t<0) return;
        w[j]=t; w.erase(w.begin()+j+1);
        metro(root,w,std::log(single.p(a)),"xor_join");
    }
}
// A quarter of append draws target closure when a closing label exists.
// Retraction uses the very same mixture at the shortened word's endpoint.
void molecular_worm() {
    bool append=U()<.5;
    int q=word.size();
    if (!append && !q) return;
    int end=append ? q : q-1;
    int close=label_for(m.pack(root.data())^m.pack(st.data()+(size_t)end*nc));
    int t=append ? (close>=0 && U()<.25 ? close : single.draw(U())) : word.back();
    double p=close<0 ? single.p(t) : .75*single.p(t)+.25*(close==t);
    vector<int> w=word;
    if (append) w.push_back(t); else w.pop_back();
    metro(root,w,append ? -std::log(p) : std::log(p),append ? "worm_app" : "worm_ret");
}
