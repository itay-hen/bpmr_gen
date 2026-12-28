// Exact evaluation of a fermion string in occupation order. At each operator
// the current bits are z XOR flips. Record initial occupation tests and the
// state-dependent and constant pieces of the Jordan-Wigner parity separately.
struct FermionBits {
    uint64_t test=0, wanted=0, parity=0;
    cplx coef;
    explicit FermionBits(const Str& s) : coef(s.coef) {
        uint64_t flips=0;
        int delta[2]={0,0};
        for (auto it=s.ops.rbegin(); it!=s.ops.rend(); ++it) {
            if (it->op!=C && it->op!=CD && it->op!=NF)
                throw std::runtime_error("molecular mode requires fermionic operators");
            uint64_t bit=1ULL<<it->c;
            uint64_t need=((it->op==CD ? 0 : bit) ^ flips) & bit;
            if ((test & bit) && (wanted & bit)!=need) coef=0;
            test |= bit; wanted |= need;
            if (it->op==NF) continue;
            delta[it->c%2] += it->op==CD ? 1 : -1;
            parity ^= bit-1;
            if (__builtin_parityll(flips & (bit-1))) coef=-coef;
            flips ^= bit;
        }
        if (delta[0] || delta[1])
            throw std::runtime_error("molecular mode requires each term to preserve alpha and beta counts");
    }
    cplx eval(uint64_t z) const {
        if ((z & test)!=wanted) return 0;
        return __builtin_parityll(z & parity) ? -coef : coef;
    }
};
