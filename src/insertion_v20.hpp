// Static observable in the open PMR ensemble. A line of the operator list reads
// Re(coefficient) Im(coefficient) length op site ... with op = cd, c or n.
// Operator products act from the right. The observable need not be Hermitian.
struct Insertion {
    vector<Str> terms;
    cplx numerator=0, denominator=0;
    long hits=0;
    void load(const string& path, const Model& m) {
        for (const auto& c:m.comps) if (c.kind!='F')
            throw std::runtime_error("insertions require fermionic components");
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot read observable "+path);
        string line;
        while (std::getline(f,line)) {
            std::istringstream in(line.substr(0,line.find('#')));
            in>>std::ws;
            if (in.eof()) continue;
            double re,im; int len;
            if (!(in>>re>>im>>len) || len<0 || !std::isfinite(re) || !std::isfinite(im))
                throw std::runtime_error("expected real part, imaginary part, operator count");
            Str term{cplx(re,im),{},0};
            string op;
            for (int j=0;j<len;j++) {
                int i;
                if (!(in>>op>>i) || (op!="cd" && op!="c" && op!="n") || i<0 || i>=m.nc)
                    throw std::runtime_error("invalid fermionic insertion");
                term.ops.push_back({Model::opcode(op),i});
            }
            if (in>>op) throw std::runtime_error("unexpected extra operator");
            terms.push_back(term);
        }
        if (terms.empty()) throw std::runtime_error("empty observable list");
    }
    void visit(const Model& m,const Sampler& s) {
        const int* start=s.st.data();
        const int* end=start+m.nc*s.word.size();
        int distance=0;
        for (int j=0;j<m.nc;++j) distance+=start[j]!=end[j];
        if (!distance) denominator+=s.R;
        // <start|O|end>. Matrix elements with the same endpoints add coherently.
        cplx element=0;
        int tmp[MAXC];
        for (const auto& term:terms) {
            cplx a=m.act(term,end,tmp);
            if (a!=cplx(0) && std::equal(tmp,tmp+m.nc,start)) element+=a;
        }
        if (element==cplx(0)) return;
        ++hits;
        const double bias=distance ? s.mu*std::pow(s.kappa,distance) : 1.;
        if (!(bias>0 && std::isfinite(bias))) throw std::runtime_error("endpoint weight out of range");
        numerator+=s.R*element/bias;
        if (!std::isfinite(std::abs(numerator))) throw std::runtime_error("insertion overflow");
    }
    void report(int bin,long per) {
        printf("INSERT_BIN %d %ld %ld %.17g %.17g %.17g %.17g\n",bin,per,hits,
                numerator.real(),numerator.imag(),denominator.real(),denominator.imag());
        numerator=denominator=0; hits=0;
    }
};
