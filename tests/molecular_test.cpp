// Compare compiled fermion strings against the unoptimized operator action.
#define main sampler_entry
#include "../src/bpmr_gen.cpp"
#undef main
#include <cassert>
int main() {
    Model m;
    m.load("tests/H4.spec");
    m.compile_molecule();
    m.prepare_shift_tables();
    int z[8], tmp[MAXC];
    assert(m.nc==8 && m.labels.size()==26);
    for (int i=0; i<256; ++i) {
        for (int j=0; j<8; ++j) z[j]=(i>>j)&1;
        assert(m.pack(z)==uint64_t(i));
        double d=0;
        for (auto& s:m.diag) d+=m.act(s,z,tmp).real();
        assert(d==m.E_raw(z));
        for (int t=0; t<26; ++t) assert(m.amp_raw(t,z)==m.amp(t,z));
    }
    Str high{1.,{{CD,63},{C,1}},0};
    assert(FermionBits(high).eval(6)==-1.);
    assert(FermionBits(high).eval(2)==1.);
    assert(FermionBits(high).eval((1ULL<<63)|2)==0.);
    Sampler s(m,1.5,4);
    s.init_molecular(true);
    s.use_worm=s.use_reroot=s.walk_check=true;
    s.mu=1.4; s.kappa=.21; s.log_lambda=std::log(.7);
    for (int t=0;t<26;++t) {
        assert(s.single.p(t)>0 && s.paired.p(t)>0);
        assert(s.label_for(s.masks[t])==t);
    }
    std::set<vector<int>> roots;
    long open=0,closed=0;
    for (int i=0;i<150000;++i) {
        s.step();
        if ((i%7)!=0) continue;
        assert(m.same_sector(s.root.data()));
        double loga=0;
        for (size_t k=0;k<s.word.size();++k) {
            const int* state=s.st.data()+k*8;
            assert(m.same_sector(state));
            loga+=std::log(std::abs(m.amp_raw(s.word[k],state))*.7);
        }
        auto defect=__builtin_popcountll(m.pack(s.root.data())^m.pack(s.st.data()+8*s.word.size()));
        if (defect) { ++open; loga+=std::log(1.4)+defect*std::log(.21); }
        else { ++closed; roots.insert(s.root); }
        assert(std::abs(s.logw-loga-log_edd(s.En,1.5))<1e-9);
    }
    assert(roots.size()==36 && open>0 && closed>0 && !s.walk_check_fail);
    for (auto key:{"worm_ret","worm_app","xor_split","xor_join","spin_swap","pair_ins","pair_del"})
        assert(s.stats[key].second>0);
    printf("All 256 determinants, 6656 label amplitudes, bit 63 and open/closed weights passed. Roots %zu/36.\n",roots.size());
}
