// Off-diagonal observables on closed walks (--closed_obs FILE[,FILE...]; same file format as --insert).
// The strings of an observable A are grouped by the permutation they contain. For a permutation of the
// Hamiltonian each occurrence in the walk contributes -(1/beta) A_ba/H_ba. For any other permutation P,
// each pair of successive operators with product P contributes
//     (1/beta) |f[E without E_j]/f[E]| A_ca/(H_cb H_ba) / K(z_a,P),
// where K(z_a,P) is the number of ordered pairs of permutations of H with product P for which both matrix
// elements are nonzero starting from z_a. K must be positive wherever A_ca is nonzero. This is tested on
// all basis states for up to 11 modes. For more modes it is tested on 2000 random basis states, which is
// necessary but not sufficient.
struct ClosedObservable {
    typedef std::vector<std::pair<int,int>> Disp;
    struct Group { vector<Str> terms; int label=-1; vector<std::pair<int,int>> pairs; };
    struct Obs { string name; vector<cplx> bins; vector<Group> groups; std::map<int,int> by_label; std::map<std::pair<int,int>,int> by_pair; cplx sum=0; };
    vector<Obs> obs;
    static cplx element(const Model& m,const vector<Str>& t,const int* z) {
        int tmp[MAXC]; cplx a=0; for (auto& s:t) a+=m.act(s,z,tmp); return a;
    }
    static cplx hop(const Model& m,int l,const int* z,int* out) {
        int tmp[MAXC]; cplx a=0;
        for (int i:m.labels[l].strs) a+=m.act(m.strs[i],z,tmp);
        std::copy(z,z+m.nc,out); for (auto& d:m.labels[l].disp) out[d.first]^=1;
        return a;
    }
    static int count(const Model& m,const Group& g,const int* z) {
        int k=0,y[MAXC],x[MAXC];
        for (auto& p:g.pairs) if (std::abs(hop(m,p.first,z,y))>1e-13 && std::abs(hop(m,p.second,y,x))>1e-13) ++k;
        return k;
    }
    void load(const string& list,const Model& m) {
        std::istringstream names(list); string name;
        while (std::getline(names,name,',')) {
            Insertion in; in.load(name,m);
            auto sites=[](const Disp& d){vector<int> s; for (auto& e:d) if (e.second&1) s.push_back(e.first); std::sort(s.begin(),s.end()); return s;};
            std::map<vector<int>,int> lab; std::map<vector<int>,int> idx; Obs o; o.name=name;
            for (size_t t=0;t<m.labels.size();++t) lab[sites(m.labels[t].disp)]=t;
            for (auto& s:in.terms) {
                std::set<int> odd; for (auto& e:s.ops) if (e.op!=NF) { if (!odd.insert(e.c).second) odd.erase(e.c); }
                vector<int> key(odd.begin(),odd.end());
                if (key.empty()) throw std::runtime_error("--closed_obs is for off-diagonal strings");
                if (!idx.count(key)) { idx[key]=o.groups.size(); o.groups.emplace_back(); }
                o.groups[idx[key]].terms.push_back(s);
            }
            for (auto& [key,g]:idx) {
                Group& G=o.groups[g];
                if (lab.count(key)) { G.label=lab[key]; o.by_label[G.label]=g; continue; }
                for (auto& [ka,a]:lab) {
                    vector<int> kb; std::set_symmetric_difference(ka.begin(),ka.end(),key.begin(),key.end(),std::back_inserter(kb));
                    if (lab.count(kb)) { G.pairs.push_back({a,lab[kb]}); o.by_pair[{a,lab[kb]}]=g; }
                }
            }
            std::mt19937_64 r(1); vector<int> z(m.nc); int y[MAXC];
            const bool all=m.nc<=11; const int trials=all ? 1<<m.nc : 2000;
            for (int n=0;n<trials;++n) {
                for (int c=0;c<m.nc;++c) z[c]=all ? n>>c&1 : r()&1;
                for (auto& G:o.groups) if (std::abs(element(m,G.terms,z.data()))>1e-13 &&
                    (G.label>=0 ? std::abs(hop(m,G.label,z.data(),y))<1e-13 : count(m,G,z.data())==0))
                    throw std::runtime_error("observable "+name+" is not covered by the transitions of the Hamiltonian");
            }
            obs.push_back(o);
        }
    }
    void visit(const Model& m,const Sampler& s,double beta) {
        const int q=s.word.size(); int y[MAXC],x[MAXC]; vector<double> nodes;
        for (auto& o:obs) {
            cplx est=0;
            for (int j=0;j<q;++j) {
                const int* z=s.st.data()+j*m.nc;
                auto a=o.by_label.find(s.word[j]);
                if (a!=o.by_label.end()) est-=element(m,o.groups[a->second].terms,z)/hop(m,s.word[j],z,y)/beta;
                if (j+1==q) continue;
                auto b=o.by_pair.find({s.word[j],s.word[j+1]});
                if (b==o.by_pair.end()) continue;
                const Group& G=o.groups[b->second]; cplx e=element(m,G.terms,z);
                if (e==cplx(0)) continue;
                cplx h=hop(m,s.word[j],z,y); h*=hop(m,s.word[j+1],y,x);
                nodes=s.En; nodes.erase(nodes.begin()+j+1);
                est+=std::exp(log_edd(nodes,beta)-s.ldd)*e/h/(beta*count(m,G,z));
            }
            o.sum+=s.R*est;
        }
    }
    void report(int bin,long closed,bool print) {
        for (size_t k=0;k<obs.size();++k) {
            if (print) printf("CLOSED_BIN %d %zu %ld %.17g %.17g\n",bin,k,closed,obs[k].sum.real(),obs[k].sum.imag());
            obs[k].bins.push_back(obs[k].sum); obs[k].sum=0;
        }
    }
    // ratio to the average sign with jackknife errors; the first entry of each bin is the sum of Re R
    void result(const vector<vector<double>>& bins) const {
        const int n=bins.size(); double w=0; for (auto& b:bins) w+=b[0];
        for (auto& o:obs) {
            cplx a=0; for (auto& x:o.bins) a+=x;
            double err[2];
            for (int part=0;part<2;++part) {
                auto get=[&](cplx x){return part ? x.imag() : x.real();};
                vector<double> jk(n); double mean=0,var=0;
                for (int b=0;b<n;++b) { jk[b]=get(a-o.bins[b])/(w-bins[b][0]); mean+=jk[b]/n; }
                for (double x:jk) var+=(x-mean)*(x-mean);
                err[part]=std::sqrt(var*(n-1)/n)*bin_error_factor(jk.data(),n);
            }
            printf("CLOSED_RESULT %s re %.12g %.12g im %.12g %.12g\n",o.name.c_str(),a.real()/w,err[0],a.imag()/w,err[1]);
        }
    }
};
