U magnitude(I n) { return n < 0 ? U(-(n+1))+1 : U(n); }

u64 mix(u64 state) {
    state = (state ^ (state >> 30)) * 0xbf58476d1ce4e5b9ULL;
    state = (state ^ (state >> 27)) * 0x94d049bb133111ebULL;
    return state ^ (state >> 31);
}

struct Random {
    u64 state;
    u64 next() { return mix(state += 0x9e3779b97f4a7c15ULL); }
    size_t index(size_t count) { return size_t(U(next()) * count >> 64); }
};

std::vector<u32> radical_table(u32 cap) {
    std::vector<u32> result(cap+1,1);
    for (u32 p = 2; p<=cap; ++p) {
        if (result[p]!=1) continue;
        for (u32 n=p; n<=cap; n+=p) result[n]*=p;
    }
    return result;
}

U combined_rad(Entry a, U coefficient, const std::vector<u32>& table, const Reporter& out) {
    U r = coefficient < table.size() ? table[u32(coefficient)]
                                    : upper_radical(coefficient,out.divisors,1000000);
    return a.radical * (r / gcd(a.radical,r));
}

void weighted_relation(Entry a, Entry b, I x, I y, U modulus, U mod_rad,
                       const std::vector<u32>& table, Reporter& out) {
    if (!x || !y || magnitude(x) > (U(1)<<124)/a.value || magnitude(y) > (U(1)<<124)/b.value)
        return;
    U ax = a.value*magnitude(x);
    U by = b.value*magnitude(y);
    if (std::max(ax,by)+std::min(ax,by) <= out.floor) return;
    U rx = combined_rad(a,magnitude(x),table,out);
    U ry = combined_rad(b,magnitude(y),table,out);
    if (gcd(rx,ry) != 1) return;
    bool sum = (x<0)==(y<0);
    out.known(ax,by,rx,ry,sum,modulus,mod_rad);
}

struct Basis { I x, y; };

template<class T>
T modular_inverse(T a,T m) {
    I t=0, next_t=1;
    T r=m, next_r=a;
    while(next_r) {
        T q=r/next_r;
        T new_r=r-q*next_r;
        I new_t=t-I(q)*next_t;
        t=next_t;
        next_t=new_t;
        r=next_r;
        next_r=new_r;
    }
    if (r!=1) return 0;
    return t<0 ? T(t+I(m)) : T(t);
}

u64 invert(u64 a,u64 m) { return modular_inverse(a,m); }

std::pair<Basis,Basis> reduce(Basis a, Basis b, long double scale_a, long double scale_b, long double w) {
    auto dot = [=](Basis u,Basis v) {
        long double x1=u.x*scale_a, y1=u.y*scale_b;
        long double x2=v.x*scale_a, y2=v.y*scale_b;
        return x1*x2+y1*y2+w*(x1+y1)*(x2+y2);
    };
    for (unsigned i=0;i<160;++i) {
        long double aa=dot(a,a);
        if (dot(b,b)<aa) {
            std::swap(a,b);
            aa=dot(a,a);
        }
        long double quotient=dot(a,b)/aa;
        if (std::abs(quotient)<=.5L || std::abs(quotient)>1.0e30L) break;
        I k=I(std::round(quotient));
        Basis candidate{b.x-k*a.x,b.y-k*a.y};
        if (dot(candidate,candidate)>=dot(b,b)) break;
        b=candidate;
    }
    return {a,b};
}

struct Supports {
    std::vector<std::vector<Entry>> groups;

    explicit Supports(const std::vector<Entry>& pool,U cap) {
        std::unordered_map<u32,size_t> group_by_radical;
        for (Entry entry:pool) {
            if (entry.value>cap) continue;
            u32 radical=entry.radical;
            auto [position,inserted]=group_by_radical.try_emplace(radical,groups.size());
            if (inserted) groups.emplace_back();
            groups[position->second].push_back(entry);
        }
    }

    Entry draw(Random& gen) const {
        const auto& group=groups[gen.index(groups.size())];
        return group[gen.index(group.size())];
    }

    Entry compatible(Random& gen,u64 forbidden) const {
        for (unsigned retry=0;retry<36;++retry) {
            size_t index=gen.index(groups.size());
            const auto& group=groups[index];
            if (std::gcd<u64>(group.front().radical,forbidden)==1)
                return group[gen.index(group.size())];
        }
        return {0,0};
    }
};

void lattice(const std::vector<Entry>& pool, u64 seed, u64 count, unsigned width,
             unsigned style, Reporter& out) {
    Random gen{seed};
    auto table=radical_table(1000000);
    Supports sides(pool,U(1)<<124);
    Supports moduli(pool,UINT64_MAX);
    if (sides.groups.empty() || moduli.groups.empty()) throw std::runtime_error("empty lattice data");
    for (u64 i=0;i<count;++i) {
        Entry a=sides.draw(gen);
        Entry b=sides.compatible(gen,a.radical);
        if (!b.value) continue;
        Entry c=moduli.compatible(gen,u64(a.radical)*b.radical);
        u64 m=u64(c.value);
        if (m<2) continue;
        long double scale_a=1,scale_b=1,w=0;
        if (style!=0) {
            long double top=std::max((long double)a.value,(long double)b.value);
            scale_a=(long double)a.value/top;
            scale_b=(long double)b.value/top;
            if (std::min(scale_a,scale_b)<1e-7L) continue;
            w=style==1 ? 1 : 24;
        }
        u64 inv=invert(a.value%m,m);
        if (!inv) continue;
        u64 residue=U(m-(b.value%m))*inv % m;
        I x=residue;
        if (residue>m/2) x-=m;
        auto [u,v]=reduce({I(m),0},{x,1},scale_a,scale_b,w);
        weighted_relation(a,b,u.x,u.y,m,c.radical,table,out);
        for (I j=1;j<=width;++j) {
            for (I k=-I(width);k<=width;++k) {
                if (gcd(magnitude(j),magnitude(k)) != 1) continue;
                weighted_relation(a,b,k*u.x+j*v.x,k*u.y+j*v.y,m,c.radical,table,out);
            }
        }
    }
}

void convergents(Entry a, Entry b, u64 bound, const std::vector<u32>& table, Reporter& out) {
    if (a.value<b.value) std::swap(a,b);
    if (a.value>b.value*bound || std::gcd(a.radical,b.radical)!=1) return;
    U numerator=a.value, denominator=b.value;
    I x0=0,y0=1,x1=1,y1=0;
    while (denominator) {
        U q=numerator/denominator;
        U rest=numerator%denominator;
        if (q>2*bound) break;
        I x=I(q)*x1+x0,y=I(q)*y1+y0;
        for (I offset : {-1,0,1}) {
            I denominator_coeff=y+offset*y1, numerator_coeff=x+offset*x1;
            if (denominator_coeff<=0 || numerator_coeff<=0 ||
                magnitude(denominator_coeff)>bound || magnitude(numerator_coeff)>bound) continue;
            weighted_relation(a,b,denominator_coeff,-numerator_coeff,1,1,table,out);
        }
        if (magnitude(x)>bound || magnitude(y)>bound) break;
        x0=x1; y0=y1; x1=x; y1=y;
        numerator=denominator; denominator=rest;
    }
}

void cf_pairs(const std::vector<Entry>& pool, u64 seed, u64 count, u64 bound, Reporter& out) {
    Random gen{seed};
    auto table=radical_table(1000000);
    for (u64 i=0;i<count;++i) {
        Entry a=pool[gen.index(pool.size())];
        Entry b=pool[gen.index(pool.size())];
        convergents(a,b,bound,table,out);
    }
}

struct IntHash {
    size_t operator()(U key) const { return mix(u64(key) ^ mix(u64(key>>64))); }
};

void sunit(const std::vector<Entry>& pool, u64 lo, u64 hi, u32 row_cap, Reporter& out) {
    std::unordered_map<U,u32,IntHash> support;
    support.reserve(pool.size()*2);
    size_t mask=1;
    while (mask<pool.size()*16) mask*=2;
    std::vector<uint64_t> filter(mask/64);
    --mask;
    IntHash hasher;
    for (Entry e:pool) {
        support.emplace(U(e.value),u32(e.radical));
        size_t h=hasher(e.value)&mask;
        filter[h/64] |= uint64_t(1)<<(h%64);
    }
    auto lookup = [&](U n) -> u32 {
        size_t h=hasher(n)&mask;
        if (!(filter[h/64]>>(h%64)&1)) return 0;
        auto it=support.find(n);
        return it==support.end() ? 0 : it->second;
    };
    auto rows=smallest_radicals(pool,row_cap);
    hi=std::min<u64>(hi,rows.size());
    for (u64 i=lo;i<hi;++i) {
        Entry a=rows[i];
        U first=a.value<out.floor ? out.floor-a.value+1 : 0;
        auto begin=std::lower_bound(pool.begin(),pool.end(),first,[](Entry x,U value){return x.value<value;});
        for (auto at=begin;at!=pool.end();++at) {
            Entry b=*at;
            if (a.value==b.value || (b.radical<=row_cap && a.value<b.value) ||
                std::gcd(a.radical,b.radical)!=1) continue;
            ++out.considered;
            U plus=a.value+b.value;
            U large=std::max(a.value,b.value);
            if (plus<=out.floor) continue;
            U small=std::min(a.value,b.value);
            if (u32 hit=lookup(plus))
                out.exact(small,large,plus,U(a.radical)*b.radical*hit);
            if (large>out.floor) {
                U diff=large-small;
                if (u32 hit=lookup(diff))
                    out.exact(diff,small,large,U(a.radical)*b.radical*hit);
            }
        }
    }
}

u64 mod_power(u64 base,unsigned exponent,u64 modulus) {
    u64 result=1;
    while (exponent) {
        if (exponent&1) result=U(result)*base%modulus;
        exponent>>=1;
        if (exponent) base=U(base)*base%modulus;
    }
    return result;
}

U capped_power(U base,unsigned n,U limit) {
    if (base==0) return 0;
    U result=1;
    for (unsigned i=0;i<n;++i) {
        if (result>limit/base) return 0;
        result*=base;
    }
    return result;
}

void lifted_relation(Entry a,Entry b,unsigned n,bool sum,U modulus,U modulus_rad,Basis vector,
                     const std::vector<u32>& table,Reporter& out,U maximum=(U(1)<<125)) {
    U x=magnitude(vector.x),y=magnitude(vector.y);
    if (!x || !y || (n%2==1 && ((vector.x<0)!=(vector.y<0))) || gcd(x,y)!=1 ||
        gcd(x,b.value)!=1 || gcd(y,a.value)!=1) return;
    U left=capped_power(x,n,(U(1)<<124)/a.value)*a.value;
    U right=capped_power(y,n,(U(1)<<124)/b.value)*b.value;
    if (!left || !right || left+right<=out.floor) return;
    if ((sum ? left+right : std::max(left,right))>maximum) return;
    U z=sum ? left+right : left>right ? left-right : right-left;
    if (!z || z%modulus!=0) return;
    U rx=combined_rad(a,x,table,out);
    U ry=combined_rad(b,y,table,out);
    out.known(left,right,rx,ry,sum,modulus,modulus_rad);
}

void lifted_relation(u32 a,u32 b,unsigned n,bool sum,u64 modulus,u32 p,Basis vector,
                     const std::vector<u32>& table,Reporter& out) {
    lifted_relation({a,table[a]},{b,table[b]},n,sum,modulus,p,vector,table,out);
}

struct PrimeRoots {
    std::vector<std::vector<u64>> roots;
    std::vector<u32> inverse,derivative;

    PrimeRoots(u32 p,unsigned n):roots(p),inverse(p),derivative(p) {
        inverse[1]=1;
        for (u32 k=2;k<p;++k) inverse[k]=p-u64(p/k)*inverse[p%k]%p;
        for (u32 r=1;r<p;++r) {
            u64 base=mod_power(r,n-1,p);
            roots[base*r%p].push_back(r);
            derivative[r]=base*n%p;
        }
    }
};

const PrimeRoots& prime_roots(u32 p,unsigned n) {
    static std::unordered_map<u64,PrimeRoots> cache;
    return cache.try_emplace(u64(p)<<32|n,p,n).first->second;
}

std::vector<u64> roots_mod_prime(u64 a,u64 b,unsigned n,bool sum,u32 p) {
    const auto& data=prime_roots(p,n);
    u64 rhs=sum ? (p-b%p)%p : b%p;
    return data.roots[rhs*data.inverse[a%p]%p];
}

u64 mod_power(u64 base,unsigned exponent,const FastRemainder& remainder) {
    u64 result=1;
    while (exponent) {
        if (exponent&1) result=remainder(U(result)*base);
        exponent>>=1;
        if (exponent) base=remainder(U(base)*base);
    }
    return result;
}

std::vector<u64> lift_roots(const std::vector<u64>& roots,u64 a,u64 b,unsigned n,bool sum,u32 p,u64 modulus) {
    u64 next=modulus*p;
    u64 rhs=sum ? (next-b%next)%next : b%next;
    FastRemainder rem(next);
    const auto& data=prime_roots(p,n);
    std::vector<u64> result;
    result.reserve(roots.size());
    u64 a_mod_prime=a%p;
    for (u64 r:roots) {
        u64 value=rem(U(a)*mod_power(r,n,rem));
        u64 difference=value>=rhs ? value-rhs : next-(rhs-value);
        u64 derivative=a_mod_prime*data.derivative[r%p]%p;
        if (derivative) {
            u64 step=((p-difference/modulus)%p)*data.inverse[derivative]%p;
            result.push_back(r+modulus*step);
        } else if (!difference) {
            for (u64 step=0;step<p;++step) result.push_back(r+modulus*step);
        }
    }
    return result;
}

void lifted(u32 begin,u32 end,u32 coefficients,u32 p,unsigned n,unsigned width,u64 min_mod,u64 max_mod,
            long double skew,Reporter& out) {
    if (!std::isfinite(skew) || skew<=0) throw std::runtime_error("invalid p-adic skew");
    auto table=radical_table(std::max(coefficients,1000000u));
    auto emit = [&](u32 a,u32 b,bool sum,u64 m,u64 root,long double weight) {
        I x=root;
        if (root>m/2) x-=m;
        auto [u,v]=reduce({I(m),0},{x,1},weight,1,0);
        lifted_relation(a,b,n,sum,m,p,u,table,out);
        for (I j=1;j<=width;++j) {
            for (I k=-I(width);k<=width;++k) {
                if (gcd(magnitude(j),magnitude(k))!=1) continue;
                lifted_relation(a,b,n,sum,m,p,{k*u.x+j*v.x,k*u.y+j*v.y},table,out);
            }
        }
    };
    for (u32 a=begin;a<end && a<=coefficients;++a) {
        if (a%p==0) continue;
        for (u32 b=a;b<=coefficients;++b) {
            if (b%p==0 || std::gcd(a,b)!=1) continue;
            long double weight=0;
            for (bool sum : {false,true}) {
                auto roots=roots_mod_prime(a,b,n,sum,p);
                for (u64 m=p; m<=max_mod && !roots.empty();) {
                    if (m>=min_mod) {
                        if (!weight) weight=std::pow((long double)a/b,1.0L/n)*skew;
                        for (u64 root:roots) emit(a,b,sum,m,root,weight);
                    }
                    if (m>max_mod/p) break;
                    roots=lift_roots(roots,a,b,n,sum,p,m);
                    m*=p;
                }
            }
        }
    }
}

U lifted_radical(u64 input,const std::vector<Divisor>& divisors) {
    U n=input,radical=1;
    for (const auto& d:divisors) {
        if (n==1 || U(d.value)*d.value>n) break;
        if (!d.divides(n)) continue;
        radical*=d.value;
        do n=d.quotient(n); while (d.divides(n));
    }
    if (n<4) return radical*n;
    return radical*upper_radical(n,{},(long double)n-1);
}

void lift_dataset(const std::string& file,u64 begin,u64 end,Reporter& out) {
    std::ifstream input(file,std::ios::binary);
    input.seekg(begin*16);
    u64 previous=0;
    U known_c_rad=1;
    for (u64 i=begin;i<end;++i) {
        std::array<u64,2> pair{};
        if (!input.read(reinterpret_cast<char*>(pair.data()),16)) break;
        u64 c=pair[0],a=pair[1],b=c-a;
        if (!a || a>b || U(c)*c*4<=out.floor) continue;
        if (c!=previous) {
            known_c_rad=lifted_radical(c,out.divisors);
            previous=c;
        }
        U rad_a=lifted_radical(a,out.divisors), rad_b=lifted_radical(b,out.divisors);
        U sides=rad_a*rad_b;
        if (sides>(U(1)<<124)/known_c_rad) continue;
        U original=known_c_rad*sides;
        auto apply=[&](U x,U y,bool different) {
            U close= different ? x-y : x+y;
            U far= different ? x+y : x-y;
            U small=close*close;
            U product=4*x*y;
            U large=far*far;
            if (!different) std::swap(small,large);
            U d=gcd(small,product);
            if (!d || !small) return;
            U final_c=large/d;
            if (final_c<=out.floor) return;
            ++out.considered;
            U extra=lifted_radical(u64(far),out.divisors);
            extra/=gcd(original,extra);
            if (extra>(U(1)<<124)/original) return;
            U rad=original*extra;
            out.exact(small/d,product/d,final_c,rad);
        };
        apply(b,a,false);
        apply(c,a,true);
        apply(c,b,true);
    }
}

void mixed_power(const std::vector<Entry>& values,u64 lo,u64 hi,unsigned exponent,u32 coeff_max,unsigned span,
                 Reporter& out) {
    auto table=radical_table(std::max(coeff_max,1000000u));
    hi=std::min<u64>(hi,values.size());
    for (u64 i=lo;i<hi;++i) {
        Entry x=values[i];
        // The input pool represents the factored side of the near-power pair.
        for (u32 coeff=1;coeff<=coeff_max;++coeff) {
            if (std::gcd(x.radical,table[coeff])!=1) continue;
            if (coeff>1 && coeff/table[coeff]>=table[coeff] && exponent>2) {
                U root=root_floor(coeff,exponent);
                if (capped_power(root,exponent,coeff)==coeff) continue;
            }
            U center=root_floor(x.value/coeff,exponent);
            if (center<=span) continue;
            for (unsigned j=0;j<2*span;++j) {
                U y=center-span+1+j;
                if (gcd(y,x.radical)!=1) continue;
                U power=capped_power(y,exponent,(U(1)<<124)/coeff);
                if (!power) continue;
                U r=combined_rad({coeff,table[coeff]},y,table,out);
                out.known(x.value,power*coeff,x.radical,r,false);
            }
        }
    }
}

void lambda_values(const std::string& file,u64 begin,u64 end,Reporter& out) {
    std::ifstream input(file,std::ios::binary);
    input.seekg(begin*16);
    for (u64 i=begin;i<end;++i) {
        std::array<u64,2> pair{};
        if (!input.read(reinterpret_cast<char*>(pair.data()),16)) break;
        U c=pair[0],a=pair[1],b=c-a;
        if (c<850 || c>U(1)<<19 || !a || a>b) continue;
        U square=c*c-a*b;
        U rhs=4*square*square*square;
        if (rhs<=out.floor) continue;
        U left=27*a*a*b*b*c*c;
        U right=(a+c)*(b+c)*(b-a);
        right*=right;
        U d=gcd(left,right);
        if (!d || !right || rhs!=left+right || rhs/d<=out.floor) continue;
        ++out.considered;
        U radical=1;
        for (U piece : {U(6),a,b,c,a+c,b+c,b-a,square}) {
            U r=lifted_radical(u64(piece),out.divisors);
            U factor=r/gcd(radical,r);
            radical*=factor;
        }
        out.exact(left/d,right/d,rhs/d,radical);
    }
}

struct Ratio {
    u64 numerator,denominator;
    u32 radical_num,radical_den;
};

long double gap(Ratio r) {
    return std::log1p((long double)(r.numerator-r.denominator)/r.denominator);
}

void write_ratios(const std::string& input,const std::string& file,unsigned width,u64 cap) {
    auto terms=load(input);
    std::ofstream out(file,std::ios::binary);
    u64 result=0;
    for (size_t i=1;i<terms.size();++i) {
        Entry a=terms[i];
        if (a.value>UINT64_MAX) break;
        for (size_t j=i>width ? i-width : 0;j<i;++j) {
            Entry b=terms[j];
            if (u64(a.radical)*b.radical>cap || std::gcd(a.radical,b.radical)!=1) continue;
            Ratio ratio{u64(a.value),u64(b.value),a.radical,b.radical};
            out.write(reinterpret_cast<const char*>(&ratio),sizeof(ratio));
            ++result;
        }
    }
    if (!out) throw std::runtime_error("cannot write ratios");
    std::cerr << "ratio pool " << file << " entries " << result << "\n";
}

void fold_pair(Ratio a,Ratio b,bool sum,u64 modulus,u64 rad,Reporter& out) {
    u64 gn=std::gcd(a.numerator,b.numerator);
    u64 gd=std::gcd(a.denominator,b.denominator);
    U x=U(a.numerator/gn)*(b.denominator/gd);
    U y=U(b.numerator/gn)*(a.denominator/gd);
    if (std::max(x,y)+std::min(x,y)<=out.floor || x==y) return;
    U rx=gcd(x,std::lcm<u64>(a.radical_num,b.radical_den));
    U ry=gcd(y,std::lcm<u64>(b.radical_num,a.radical_den));
    out.known(x,y,rx,ry,sum,modulus,rad);
}

struct FoldKey { u64 key; double log_gap; u32 index; bool negative; };

void fold(const std::string& file,u64 modulus,u64 rad,u32 width,u64 first,u64 last,Reporter& out) {
    std::ifstream in(file,std::ios::binary|std::ios::ate);
    auto bytes=in.tellg();
    if (bytes<0 || bytes%sizeof(Ratio)) throw std::runtime_error("invalid ratio pool");
    std::vector<Ratio> ratios(bytes/sizeof(Ratio));
    in.seekg(0);
    if (!in.read(reinterpret_cast<char*>(ratios.data()),bytes)) throw std::runtime_error("cannot read ratios");
    if (ratios.size()>UINT32_MAX || !modulus) throw std::runtime_error("invalid fold parameters");
    std::vector<FoldKey> keys;
    keys.reserve(ratios.size());
    std::unordered_map<u64,u64,IntHash> cache;
    for (u32 i=0;i<ratios.size();++i) {
        Ratio r=ratios[i];
        double d=gap(r);
        if (modulus==1) {
            keys.push_back({0,d,i,false});
        } else if (std::gcd(u64(r.radical_num)*r.radical_den,rad)==1) {
            auto [pos,added]=cache.try_emplace(r.denominator,0);
            if (added) pos->second=invert(r.denominator%modulus,modulus);
            u64 value=U(pos->second)*(r.numerator%modulus)%modulus;
            bool negative=value>modulus/2;
            keys.push_back({negative ? modulus-value : value,d,i,negative});
        }
    }
    std::sort(keys.begin(),keys.end(),[](const FoldKey& x,const FoldKey& y){
        if (x.key!=y.key) return x.key<y.key;
        return x.log_gap<y.log_gap;
    });
    last=std::min<u64>(last,keys.size());
    for (u64 i=std::max<u64>(1,first);i<last;++i) {
        u64 stop=i>width ? i-width : 0;
        for (u64 j=i;j>stop && keys[i].key==keys[j-1].key;--j) {
            fold_pair(ratios[keys[i].index],ratios[keys[j-1].index],
                      keys[i].negative!=keys[j-1].negative,modulus,rad,out);
        }
    }
}

std::vector<u64> unit_roots(u64 a,u64 b,unsigned n,bool sum,u32 p,u64 limit) {
    auto roots=roots_mod_prime(a,b,n,sum,p);
    for (u64 m=p; m<limit && !roots.empty();m*=p)
        roots=lift_roots(roots,a,b,n,sum,p,m);
    return roots;
}

I floor_quotient(I n,I positive) {
    return n/positive-(n%positive<0);
}

I ceil_quotient(I n,I positive) {
    return n/positive+(n%positive>0);
}

template<class Callback>
void lattice_box(Basis u,Basis v,I xmax,I ymax,Callback&& visit,I xmin=1,I ymin=1) {
    I determinant=u.x*v.y-u.y*v.x;
    if (determinant<0) {
        v={-v.x,-v.y};
        determinant=-determinant;
    }
    // For a point s*u+t*v, the extrema of det(u, point) are at the box corners.
    I base=u.x*ymin-u.y*xmin;
    I dx=-u.y*(xmax-xmin),dy=u.x*(ymax-ymin);
    I first=ceil_quotient(base+std::min<I>(0,dx)+std::min<I>(0,dy),determinant);
    I last=floor_quotient(base+std::max<I>(0,dx)+std::max<I>(0,dy),determinant);
    for (I t=first;t<=last;++t) {
        I lo=std::numeric_limits<I>::min(),hi=std::numeric_limits<I>::max();
        auto restrict=[&](I step,I offset,I minimum,I maximum) {
            if (!step) return offset>=minimum && offset<=maximum;
            I lower=minimum-offset,upper=maximum-offset;
            if (step<0) {
                step=-step;
                std::swap(lower,upper);
                lower=-lower;
                upper=-upper;
            }
            lo=std::max(lo,ceil_quotient(lower,step));
            hi=std::min(hi,floor_quotient(upper,step));
            return lo<=hi;
        };
        I x=t*v.x,y=t*v.y;
        if (!restrict(u.x,x,xmin,xmax) || !restrict(u.y,y,ymin,ymax)) continue;
        if (!t) {
            // Any other coefficient is a nonprimitive multiple of u.
            for (I s:{-1,1}) if (lo<=s && s<=hi) visit(Basis{s*u.x,s*u.y});
            continue;
        }
        for (I s=lo;s<=hi;++s)
            if (gcd(magnitude(s),magnitude(t))==1) visit(Basis{x+s*u.x,y+s*u.y});
    }
}

u64 join_roots(u64 rp,u64 rq,u64 pm,u64 qm,u64 inverse) {
    u64 rem=rp%qm;
    rem=rq>=rem ? rq-rem : qm-(rem-rq);
    return rp+pm*u64(U(rem)*inverse%qm);
}

struct PowerLiftModulus { u32 prime; u64 value; };

void wide_power_cell(Entry a,Entry b,unsigned degree,U maximum,std::span<const PowerLiftModulus> powers,
                     const std::vector<u32>& table,Reporter& out) {
    if (degree<2 || degree>16 || maximum<=out.floor || maximum>(U(1)<<120) ||
        !a.value || !b.value || !a.radical || !b.radical || powers.empty())
        throw std::runtime_error("invalid wide p-adic cell");
    if (a.value>maximum || b.value>maximum || std::gcd(a.radical,b.radical)!=1) return;
    const U xmax=root_floor(maximum/a.value,degree),ymax=root_floor(maximum/b.value,degree);
    U modulus=1,radical=1;
    for (const PowerLiftModulus& field:powers) {
        if (!field.value || field.prime<2 || field.value<field.prime || radical%field.prime==0)
            throw std::runtime_error("invalid or repeated prime power in wide p-adic cell");
        if (a.radical%field.prime==0 || b.radical%field.prime==0) return;
        if (modulus>(U(1)<<120)/field.value) return;
        modulus*=field.value;
        radical*=field.prime;
    }
    for (bool sum:{false,true}) {
        U prev=1;
        std::vector<U> residues{0},next;
        for (const PowerLiftModulus& field:powers) {
            const auto roots=unit_roots(a.value%field.value,b.value%field.value,
                                        degree,sum,field.prime,field.value);
            u64 inverse=invert(prev%field.value,field.value);
            next.clear();
            next.reserve(residues.size()*roots.size());
            for (U r:residues) {
                u64 rem=r%field.value;
                for (u64 s:roots) {
                    u64 delta=s>=rem ? s-rem : field.value-(rem-s);
                    U digit=U(delta)*inverse%field.value;
                    next.push_back(r+prev*digit);
                }
            }
            residues.swap(next);
            if (residues.empty()) break;
            prev*=field.value;
        }
        for (U residue:residues) {
            Basis prior{I(modulus),0},current{I(residue),1};
            // Euclidean steps leave opposite signs in the second coordinate
            // and keep each determinant product at most the modulus.
            while (current.x>I(xmax)) {
                I quotient=prior.x/current.x;
                Basis next_basis{prior.x-quotient*current.x,prior.y-quotient*current.y};
                prior=current;
                current=next_basis;
            }
            lattice_box(current,prior,I(xmax),I(ymax),[&](Basis point) {
                lifted_relation(a,b,degree,sum,modulus,radical,point,table,out,maximum);
            });
        }
    }
}

struct MixedPowerRoot {
    u32 prime;
    unsigned degree;
    u64 modulus,ratio;
    const PrimeRoots& data;
    std::vector<FastRemainder> levels;
    std::vector<u64> roots,next;

    MixedPowerRoot(u32 p,unsigned exponent,unsigned degree,Entry a,Entry b)
        : prime(p),degree(degree),modulus(u64(capped_power(p,exponent,UINT64_MAX))),data(prime_roots(p,degree)) {
        if (!modulus || modulus<p) throw std::runtime_error("invalid mixed-power modulus");
        u64 inverse=invert(b.value%modulus,modulus);
        if (!inverse || a.value%p==0) throw std::runtime_error("mixed-power coefficient is not a unit");
        ratio=(a.value%modulus)*inverse%modulus;
        for (u64 m=p;m<modulus;) {
            m*=p;
            levels.emplace_back(m);
        }
    }

    const std::vector<u64>& solve(u64 x,unsigned exponent,bool sum) {
        if (levels.empty()) {
            u64 rhs=U(ratio)*mod_power(x%prime,exponent,prime)%prime;
            return data.roots[sum && rhs ? prime-rhs : rhs];
        }
        const auto& largest=levels.back();
        u64 rhs=largest(U(ratio)*mod_power(largest(x),exponent,largest));
        if (sum && rhs) rhs=modulus-rhs;
        const auto& base=data.roots[rhs%prime];
        if (base.empty()) return base;
        roots.assign(base.begin(),base.end());
        u64 m=prime;
        for (const auto& remainder:levels) {
            u64 target=remainder(rhs);
            next.clear();
            for (u64 y:roots) {
                u64 value=degree==2 ? remainder(U(y)*y) : mod_power(y,degree,remainder);
                u64 delta=value>=target ? value-target : remainder.modulus-(target-value);
                u32 derivative=data.derivative[y%prime];
                if (derivative) {
                    u64 digit=delta ? prime-delta/m : 0;
                    next.push_back(y+m*(digit*data.inverse[derivative]%prime));
                } else if (!delta) {
                    for (u32 digit=0;digit<prime;++digit) next.push_back(y+m*digit);
                }
            }
            roots.swap(next);
            if (roots.empty()) break;
            m=remainder.modulus;
        }
        return roots;
    }
};

void mixed_power_crt(Entry a,Entry b,unsigned m,unsigned n,u32 p,unsigned e,u32 q,unsigned f,
                     u64 begin,u64 end,U maximum,Reporter& out) {
    if (!a.value || !b.value || !a.radical || !b.radical || m<2 || n<2 || m==n || p<2 || !e ||
        (q && (q<2 || q==p || !f || U(p)*q>UINT32_MAX)) || maximum<=out.floor || maximum>(U(1)<<124))
        throw std::runtime_error("invalid mixed-power search");
    u32 forced_radical=q ? p*q : p;
    if (std::gcd(a.radical,b.radical)!=1 || std::gcd(a.radical,forced_radical)!=1 ||
        std::gcd(b.radical,forced_radical)!=1) return;
    MixedPowerRoot first(p,e,n,a,b);
    std::optional<MixedPowerRoot> secondary;
    if (q) secondary.emplace(q,f,n,a,b);
    u64 second=q ? secondary->modulus : 1;
    if (U(first.modulus)*second>UINT64_MAX) throw std::runtime_error("mixed-power CRT modulus is too large");
    u64 modulus=first.modulus*second;
    u64 inverse=q ? invert(first.modulus%second,second) : 0;
    u64 xmax=root_floor(maximum/a.value,m),ymax=root_floor(maximum/b.value,n);
    end=std::min(end,xmax+1);
    auto table=radical_table(1000000);
    for (u64 x=std::max<u64>(1,begin);x<end;++x) {
        if (x%p==0 || (q && x%q==0) || gcd(x,b.value)!=1) continue;
        U left=capped_power(x,m,maximum/a.value)*a.value;
        U rx=0;
        for (bool sum:{false,true}) {
            const auto& roots=first.solve(x,m,sum);
            if (roots.empty()) continue;
            auto inspect=[&](u64 start) {
                for (u64 y=start;y<=ymax;) {
                    if (std::gcd(x,y)==1 && gcd(y,a.value)==1) {
                        U right=capped_power(y,n,maximum/b.value)*b.value;
                        U c=sum ? left+right : std::max(left,right);
                        if (c>out.floor && c<=maximum && (sum || left!=right)) {
                            if (!rx) rx=combined_rad(a,x,table,out);
                            U ry=combined_rad(b,y,table,out);
                            out.known(left,right,rx,ry,sum,modulus,forced_radical);
                        }
                    }
                    if (modulus>ymax-y) break;
                    y+=modulus;
                }
            };
            if (q) {
                const auto& other=secondary->solve(x,m,sum);
                for (u64 r:roots)
                    for (u64 s:other) inspect(join_roots(r,s,first.modulus,second,inverse));
            } else {
                for (u64 r:roots) inspect(r);
            }
        }
    }
}

struct PadicBox {
    u32 p,q;
    unsigned n;
    U maximum,volume;
    u64 second,first_limit;
    u32 forced_radical;
    u64 diagonal;
    Reporter& out;
    std::vector<u32> table;

    PadicBox(u32 p,u32 q,unsigned n,U maximum,u32 density,unsigned second_exponent,Reporter& out,
             u32 table_cap=1000000,u64 diagonal=0)
        : p(p),q(q),n(n),maximum(maximum),diagonal(diagonal),out(out) {
        if (out.floor>=maximum || maximum>(U(1)<<124) || p<2 || n<2 || !density ||
            (q && (q<2 || q==p || !second_exponent || U(p)*q>UINT32_MAX)))
            throw std::runtime_error("invalid p-adic lattice box");
        second=q ? u64(capped_power(q,second_exponent,UINT64_MAX)) : 1;
        if (!second || second>UINT64_MAX/p) throw std::runtime_error("invalid secondary prime power");
        first_limit=UINT64_MAX/second;
        forced_radical=q ? p*q : p;
        volume=U(density)*second;
        table=radical_table(table_cap);
    }

    void search(Entry a,Entry b,u64 xmax,u64 ymax) const {
        if (!xmax || !ymax || !a.radical || !b.radical || std::gcd(a.radical,b.radical)!=1 ||
            std::gcd(a.radical,forced_radical)!=1 || std::gcd(b.radical,forced_radical)!=1) return;
        u64 av=a.value,bv=b.value;
        U area=U(xmax)*ymax;
        constexpr I scale=I(1)<<32;
        I slope=0,gap=0;
        if (diagonal) {
            if (std::max(xmax,ymax)>(u64(1)<<44)) return;
            slope=I(.5L+scale*std::pow((long double)bv/av,1.0L/n));
            gap=std::max<I>(1,scale*xmax/diagonal);
            area=(2*U(gap)*ymax+scale-1)/scale;
        }
        U target=(area+volume-1)/volume;
        u64 first=p;
        // Higher lifts only remove points. Scoring strips the full valuation.
        while (first<target && first<=first_limit/p) first*=p;
        if (first<target) return;
        u64 modulus=first*second;
        u64 inverse=q ? invert(first%second,second) : 0;
        for (bool sum:{false,true}) {
            if (sum && diagonal) break;
            auto first_roots=unit_roots(av,bv,n,sum,p,first);
            if (first_roots.empty()) continue;
            auto inspect=[&](u64 root) {
                if (diagonal) {
                    // The strip is a box in coordinates (scale*x-slope*y, y).
                    I stride=scale*modulus;
                    I center=(scale*root-slope)%stride;
                    if (center>stride/2) center-=stride;
                    if (center<-stride/2) center+=stride;
                    auto [u,v]=reduce({stride,0},{center,1},1.0L/gap,1.0L/ymax,0);
                    lattice_box(u,v,gap,ymax,[&](Basis point) {
                        I x=(point.x+slope*point.y)/scale;
                        if (x>0 && x<=xmax)
                            lifted_relation(a,b,n,false,modulus,forced_radical,{x,point.y},table,out,maximum);
                    },-gap);
                    return;
                }
                I x=root;
                if (root>modulus/2) x-=modulus;
                auto [u,v]=reduce({I(modulus),0},{x,1},ymax,xmax,0);
                lattice_box(u,v,xmax,ymax,[&](Basis point) {
                    lifted_relation(a,b,n,sum,modulus,forced_radical,point,table,out,maximum);
                });
            };
            if (q) {
                auto second_roots=unit_roots(av,bv,n,sum,q,second);
                for (u64 rp:first_roots)
                    for (u64 rq:second_roots) inspect(join_roots(rp,rq,first,second,inverse));
            } else {
                for (u64 root:first_roots) inspect(root);
            }
        }
    }

    void search(Entry a,Entry b) const {
        if (!a.value || !b.value || a.value>UINT64_MAX || b.value>UINT64_MAX)
            throw std::runtime_error("unsupported wide p-adic coefficients");
        search(a,b,u64(root_floor(maximum/a.value,n)),u64(root_floor(maximum/b.value,n)));
    }
};

void lifted_box(u32 lo,u32 hi,u32 cap,u32 p,unsigned n,U maximum,u32 density,Reporter& out,
                u32 q=0,unsigned second_exponent=0,u64 diagonal=0) {
    PadicBox box(p,q,n,maximum,density,second_exponent,out,std::max(1000000u,cap),diagonal);
    std::vector<u64> limits(cap+1);
    for (u32 a=1;a<=cap;++a) limits[a]=u64(root_floor(maximum/a,n));
    for (u32 a=std::max(1u,lo);a<hi && a<=cap;++a) {
        if (std::gcd(box.table[a],box.forced_radical)!=1) continue;
        for (u32 b=a;b<=cap;++b)
            box.search({a,box.table[a]},{b,box.table[b]},limits[a],limits[b]);
    }
}

void crt_roots(u32 lo,u32 hi,u32 cap,u32 p,u32 q,unsigned n,u64 pm,u64 qm,unsigned width,unsigned weight,
               Reporter& out) {
    if (p==q || !pm || !qm || U(pm)*qm>UINT64_MAX) throw std::runtime_error("invalid CRT moduli");
    u64 modulus=pm*qm;
    u64 inverse=invert(pm%qm,qm);
    if (!inverse) throw std::runtime_error("CRT moduli are not coprime");
    auto table=radical_table(std::max(1000000u,cap));
    for (u32 a=lo;a<hi && a<=cap;++a) {
        if (a%p==0 || a%q==0) continue;
        for (u32 b=a;b<=cap;++b) {
            if (b%p==0 || b%q==0 || std::gcd(a,b)!=1) continue;
            for (bool sum : {false,true}) {
                auto first=unit_roots(a,b,n,sum,p,pm);
                if (first.empty()) continue;
                auto second=unit_roots(a,b,n,sum,q,qm);
                if (second.empty()) continue;
                long double scale=std::pow((long double)a/b,1.0L/n);
                for (u64 rp:first) {
                    for (u64 rq:second) {
                        u64 t=join_roots(rp,rq,pm,qm,inverse);
                        I x=t;
                        if (t>modulus/2) x-=modulus;
                        auto [u,v]=reduce({I(modulus),0},{x,1},scale,sum ? 1 : -1,sum ? 0 : weight);
                        lifted_relation(a,b,n,sum,modulus,p*q,u,table,out);
                        for (I j=1;j<=width;++j) {
                            for (I k=-I(width);k<=width;++k) {
                                if (gcd(magnitude(j),magnitude(k))!=1) continue;
                                lifted_relation(a,b,n,sum,modulus,p*q,{k*u.x+j*v.x,k*u.y+j*v.y},table,out);
                            }
                        }
                    }
                }
            }
        }
    }
}

void catalog_ratios(const std::string& input,const std::string& output,u64 lo,u64 hi,u64 cap,u32 trial) {
    std::ifstream in(input,std::ios::binary);
    std::ofstream out(output,std::ios::binary);
    auto divisors=divs(trial);
    u64 previous=0,crad=1,count=0;
    std::array<u64,2> row{};
    while (in.read(reinterpret_cast<char*>(row.data()),16)) {
        u64 c=row[0],a=row[1],b=c-a;
        if (c<lo || c>hi) continue;
        if (c!=previous) {
            crad=lifted_radical(c,divisors);
            previous=c;
        }
        u64 arad=lifted_radical(a,divisors), brad=lifted_radical(b,divisors);
        for (auto values : {std::array<u64,4>{c,b,crad,brad},{c,a,crad,arad},{b,a,brad,arad}}) {
            if (U(values[2])*values[3]>cap || values[0]==values[1]) continue;
            Ratio ratio{values[0],values[1],u32(values[2]),u32(values[3])};
            out.write(reinterpret_cast<const char*>(&ratio),sizeof(ratio));
            ++count;
            if (ratio.numerator<=UINT32_MAX) {
                ratio.numerator*=ratio.numerator;
                ratio.denominator*=ratio.denominator;
                out.write(reinterpret_cast<const char*>(&ratio),sizeof(ratio));
                ++count;
            }
        }
    }
    if (!in.eof() || !out) throw std::runtime_error("cannot generate catalogue ratios");
    std::cerr << "catalogue ratio pool " << output << " entries " << count << "\n";
}

void quadratic_norm(int d,u32 first,u32 last,u32 max_t,unsigned steps,Reporter& out) {
    if (!d || std::abs(d)>10000) throw std::runtime_error("unsupported quadratic coefficient");
    constexpr U max_coordinate=U(1)<<60;
    constexpr U max_norm=U(1)<<124;
    u64 rad_d=lifted_radical(std::abs(d),out.divisors);
    for (u32 s=first;s<last;++s) {
        for (u32 t=1;t<=max_t;++t) {
            if (std::gcd(s,t)!=1) continue;
            I base=I(s)*s+I(d)*t*t;
            if (base<1 || base>UINT64_MAX) continue;
            u64 rad_base=lifted_radical(u64(base),out.divisors);
            I x=1,y=0;
            U norm=1;
            for (unsigned n=1;n<=steps;++n) {
                if (norm>max_norm/U(base)) break;
                I next_x=I(s)*x-I(d)*t*y;
                I next_y=I(t)*x+I(s)*y;
                x=next_x;
                y=next_y;
                norm*=U(base);
                U abs_x=magnitude(x),abs_y=magnitude(y);
                if (abs_x>max_coordinate || abs_y>max_coordinate || abs_y*abs_y>max_norm/std::abs(d))
                    break;
                U x2=abs_x*abs_x,y2=abs_y*abs_y*std::abs(d);
                if (!x2 || !y2) continue;
                U larger=d>0 ? norm : x2;
                if (larger<=out.floor) continue;
                U g=gcd(x2,y2);
                if (larger/g<=out.floor) continue;
                ++out.considered;
                U rad_x=lifted_radical(u64(abs_x),out.divisors);
                U rad_y=lifted_radical(u64(abs_y),out.divisors);
                U rx=gcd(rad_x,x2/g);
                U ry=gcd(rad_y*rad_d,y2/g);
                U rz=gcd(rad_base,norm/g);
                if (rx*ry>(U(1)<<124)/rz) continue;
                U rad=rx*ry*rz;
                U small=d>0 ? x2 : norm;
                out.exact(small/g,y2/g,larger/g,rad);
            }
        }
    }
}

void constrained(u64 seed,u64 count,unsigned style,Reporter& out) {
    Random rng{seed};
    auto table=radical_table(1000000);
    auto small=primes(131);
    for (u64 i=0;i<count;++i) {
        unsigned n=std::array<unsigned,9>{2,3,3,3,4,4,5,5,7}[rng.index(9)];
        u32 p=small[rng.index(small.size())];
        u32 a=1+rng.index(107),b=1+rng.index(107);
        if (a%p==0 || b%p==0 || std::gcd(a,b)!=1) continue;
        bool sum=rng.index(4)==0;
        auto roots=roots_mod_prime(a,b,n,sum,p);
        if (roots.empty()) continue;
        u32 px=small[rng.index(15)],py=small[rng.index(15)];
        if (px==p || py==p || px==py || b%px==0 || a%py==0) continue;
        const u32 ex=1+rng.index(11),ey=rng.index(7);
        u64 dx=u64(capped_power(px,ex,1000000000ULL)),dy=u64(capped_power(py,ey,10000000ULL));
        if (!dx || !dy) continue;
        double desired=2*(21+9.0*rng.index(32)/31)/n;
        desired-=std::log10((double)dx)+std::log10((double)dy);
        desired+=double(int(rng.index(13))-4)*.55;
        auto exp=static_cast<unsigned>(std::clamp(std::round(desired/std::log10(p)),2.0,55.0));
        u64 modulus=u64(capped_power(p,exp,UINT64_MAX));
        if (!modulus || modulus<10000) continue;
        for (u64 m=p;m<modulus && !roots.empty();m*=p)
            roots=lift_roots(roots,a,b,n,sum,p,m);
        if (roots.empty()) continue;
        u64 inv=invert(dx%modulus,modulus);
        long double wx=style==0 ? 1 : dx*std::pow((long double)a/b,1.0L/n);
        long double wy=style==0 ? 1 : dy;
        long double bias=style==2 ? 6 : 0;
        if (!sum && style==2) wy=-wy;
        for (u64 r:roots) {
            u64 t=U(r)*dy%modulus;
            t=U(t)*inv%modulus;
            I x=t;
            if (t>modulus/2) x-=modulus;
            auto [u,v]=reduce({I(modulus),0},{x,1},wx,wy,bias);
            for (const auto& vector:std::array<Basis,7>{u,v,{u.x+v.x,u.y+v.y},{u.x-v.x,u.y-v.y},
                       {2*u.x+v.x,2*u.y+v.y},{2*u.x-v.x,2*u.y-v.y},{u.x+2*v.x,u.y+2*v.y}}) {
                lifted_relation(a,b,n,sum,modulus,p,{vector.x*dx,vector.y*dy},table,out);
            }
        }
    }
}

class MappedEntries {
    const Entry* data=nullptr;
    size_t length=0;

public:
    explicit MappedEntries(const std::string& path) {
        int fd=open(path.c_str(),O_RDONLY);
        if (fd<0) throw std::runtime_error("cannot open " + path);
        struct stat file{};
        if (fstat(fd,&file)!=0 || file.st_size<=0 || file.st_size%sizeof(Entry)) {
            close(fd);
            throw std::runtime_error("invalid mapped pool " + path);
        }
        length=file.st_size;
        void* address=mmap(nullptr,length,PROT_READ,MAP_SHARED,fd,0);
        close(fd);
        if (address==MAP_FAILED) throw std::runtime_error("cannot map " + path);
        data=static_cast<const Entry*>(address);
    }

    MappedEntries(const MappedEntries&)=delete;
    MappedEntries& operator=(const MappedEntries&)=delete;

    ~MappedEntries() {
        if (data) munmap(const_cast<Entry*>(data),length);
    }

    const Entry* begin() const { return data; }
    const Entry* end() const { return data+length/sizeof(Entry); }
    size_t size() const { return length/sizeof(Entry); }
};

void wide_power_sweep(const std::string& file,u64 seed,u64 count,unsigned degree,U maximum,
                      unsigned fields,u32 density,u64 coefficient_cap,Reporter& out) {
    if (degree<2 || degree>16 || maximum<=out.floor || maximum>(U(1)<<120) ||
        fields<2 || fields>4 || !density || !coefficient_cap)
        throw std::runtime_error("invalid wide p-adic sweep");
    MappedEntries coefficients(file);
    std::vector<std::span<const Entry>> bands;
    auto begin=coefficients.begin();
    for (U edge=10;edge/10<=coefficient_cap && begin!=coefficients.end();edge*=10) {
        auto end=std::upper_bound(begin,coefficients.end(),std::min<U>(edge-1,coefficient_cap),
            [](U value,const Entry& entry){return value<entry.value;});
        if (begin!=end) bands.emplace_back(begin,end);
        begin=end;
    }
    if (bands.empty()) return;
    auto draw=[&](Random& rng) {
        auto band=bands[rng.index(bands.size())];
        return band[rng.index(band.size())];
    };
    auto ps=primes(313);
    auto table=radical_table(1000000);
    Random rng{seed};
    for (u64 i=0;i<count;++i) {
        Entry a=draw(rng),b=draw(rng);
        for (unsigned retry=0;std::gcd(a.radical,b.radical)!=1 && retry<8;++retry) b=draw(rng);
        if (std::gcd(a.radical,b.radical)!=1 || a.value>maximum || b.value>maximum) continue;
        U area=root_floor(maximum/a.value,degree)*root_floor(maximum/b.value,degree);
        long double digits=std::log10(std::max<long double>(1,(long double)area/density));
        std::array<unsigned,4> weights{};
        unsigned total=0;
        for (unsigned j=0;j<fields;++j) {
            weights[j]=3+rng.index(17);
            total+=weights[j];
        }
        std::array<PowerLiftModulus,4> powers{};
        U used=U(a.radical)*b.radical,modulus=1;
        for (unsigned j=0;j<fields;++j) {
            u32 p=0;
            for (unsigned retry=0;retry<16;++retry) {
                u32 option=ps[rng.index(rng.index(3) ? 24 : ps.size())];
                if (used%option) { p=option; break; }
            }
            if (!p) break;
            unsigned exponent=std::clamp(std::lround(digits*weights[j]/(total*std::log10((long double)p))),
                                         2L,63L);
            U factor=capped_power(p,exponent,UINT64_MAX);
            if (!factor || modulus>(U(1)<<120)/factor) break;
            powers[j]={p,u64(factor)};
            used*=p;
            modulus*=factor;
        }
        if (powers[fields-1].value && area>=modulus/4 && area/modulus<=std::max<u64>(60000,density*10ULL))
            wide_power_cell(a,b,degree,maximum,std::span(powers.data(),fields),table,out);
    }
}

void lifted_coefficient_sweep(const std::string& file,u64 seed,u64 count,u32 p,unsigned n,U maximum,
                              u32 density,u32 q,unsigned second_exponent,Reporter& out,u64 diagonal=0) {
    PadicBox box(p,q,n,maximum,density,second_exponent,out,1000000,diagonal);
    MappedEntries pool(file);
    U minimum_power=capped_power(12,n,maximum);
    if (!minimum_power) return;
    U limit=std::min<U>(UINT64_MAX,maximum/minimum_power);
    std::vector<std::pair<const Entry*,const Entry*>> bands;
    auto first=pool.begin();
    for (U next=10;next/10<=limit && first!=pool.end();next*=10) {
        auto last=std::upper_bound(first,pool.end(),std::min(limit,next-1),
            [](U value,const Entry& e){return value<e.value;});
        if (last!=first) bands.emplace_back(first,last);
        first=last;
    }
    if (bands.empty()) return;
    Random rng{seed};
    auto draw=[&] {
        auto [lo,hi]=bands[rng.index(bands.size())];
        return lo[rng.index(hi-lo)];
    };
    for (u64 i=0;i<count;++i) {
        Entry a=draw();
        if (std::gcd(a.radical,box.forced_radical)!=1) continue;
        for (unsigned retry=0;retry<8;++retry) {
            Entry b=draw();
            if (std::gcd(a.radical,b.radical)!=1 || std::gcd(b.radical,box.forced_radical)!=1) continue;
            box.search(a,b);
            break;
        }
    }
}

template<class Callback>
void selected_convergents(U numerator,U denominator,U xlimit,U ystart,U ylimit,Callback&& visit) {
    if (numerator<denominator && ystart==1 && ylimit) visit(0,1);
    U xp=0,x=1,yp=1,y=0;
    while (denominator) {
        U partial=numerator/denominator;
        U remainder=numerator%denominator;
        numerator=denominator;
        denominator=remainder;
        U allowed=partial;
        if (x) allowed=std::min(allowed,(xlimit-xp)/x);
        if (y) allowed=std::min(allowed,(ylimit-yp)/y);
        if (allowed) {
            // Try selected intermediate fractions before reaching the next convergent.
            std::array<U,5> steps{1,allowed/2,allowed-1,allowed,0};
            if (y && yp<ystart) steps[4]=(ystart-yp+y-1)/y;
            std::sort(steps.begin(),steps.end());
            auto last=std::unique(steps.begin(),steps.end());
            for (auto k=steps.begin();k!=last;++k) {
                if (!*k || *k>allowed) continue;
                U u=xp+*k*x,v=yp+*k*y;
                if (v>=ystart) visit(u,v);
            }
        }
        if (partial>allowed) break;
        U next=xp+partial*x;
        xp=x;
        x=next;
        next=yp+partial*y;
        yp=y;
        y=next;
    }
}

class PoweredFractions {
    unsigned degree;
    U maximum;
    Reporter& out;
    std::vector<u32> table;
    mpz_t approximation;

    U root(u64 a,u64 b,unsigned precision) {
        mpz_set_ui(approximation,b);
        mpz_mul_2exp(approximation,approximation,precision*degree);
        mpz_fdiv_q_ui(approximation,approximation,a);
        mpz_root(approximation,approximation,degree);
        std::array<u64,2> words{};
        mpz_export(words.data(),nullptr,-1,sizeof(u64),0,0,approximation);
        return (U(words[1])<<64)|words[0];
    }

public:
    PoweredFractions(unsigned n,U high,Reporter& reporter)
        : degree(n),maximum(high),out(reporter),table(radical_table(1000000)) {
        if (n<2 || n>12 || high<=out.floor || high>(U(1)<<124))
            throw std::runtime_error("invalid powered continued-fraction bounds");
        mpz_init(approximation);
    }
    PoweredFractions(const PoweredFractions&)=delete;
    PoweredFractions& operator=(const PoweredFractions&)=delete;
    ~PoweredFractions() { mpz_clear(approximation); }

    void search(Entry a,Entry b,u32 p,u32 q,u64 second,u64 density) {
        if (!a.value || !b.value || a.value>UINT64_MAX || b.value>UINT64_MAX ||
            a.value==b.value || std::gcd(a.radical,b.radical)!=1) return;
        if (a.value<b.value) std::swap(a,b);
        const U xmax=std::min(root_floor(maximum/a.value,degree),U(1)<<48);
        const U ymax=std::min(root_floor(maximum/b.value,degree),U(1)<<48);
        const U ymin=std::max<U>(1,root_floor(out.floor/b.value/2,degree));
        if (!xmax || !ymax || ymin>ymax) return;
        const u64 av=a.value,bv=b.value;
        if (!p) {
            constexpr unsigned precision=112;
            selected_convergents(root(av,bv,precision),U(1)<<precision,xmax,ymin,ymax,[&](U x,U y) {
                lifted_relation(a,b,degree,false,1,1,{I(x),I(y)},table,out,maximum);
            });
            return;
        }
        const u32 forced=p*(q ? q : 1);
        if (std::gcd(a.radical,forced)!=1 || std::gcd(b.radical,forced)!=1) return;
        const u64 limit=UINT64_MAX/second;
        const U target=xmax*ymax/(U(density)*second);
        u64 first=p;
        while (first<target && first<=limit/p) first*=p;
        // Search the selected lift and the adjacent lower and higher lifts.
        u64 last=first<=limit/p ? first*p : first;
        if (first>p) first/=p;
        auto roots=unit_roots(av,bv,degree,false,p,first);
        if (roots.empty()) return;
        auto secondary=q ? unit_roots(av,bv,degree,false,q,second) : std::vector<u64>{0};
        if (secondary.empty()) return;
        constexpr unsigned precision=64;
        const U scale=U(1)<<precision;
        const U real_root=root(av,bv,precision);
        for (u64 pm=first;!roots.empty();) {
            u64 modulus=pm*second;
            u64 inverse=q ? invert(pm%second,second) : 0;
            for (u64 rp:roots) for (u64 rq:secondary) {
                u64 residue=q ? join_roots(rp,rq,pm,second,inverse) : rp;
                // x = residue*y - modulus*u approaches (b/a)^(1/n)*y.
                // Approximate u/y to make the powered terms nearly cancel.
                U numerator=U(residue)*scale-real_root;
                selected_convergents(numerator,U(modulus)*scale,ymax,ymin,ymax,[&](U u,U y) {
                    I x=I(U(residue)*y)-I(U(modulus)*u);
                    if (x>0 && U(x)<=xmax)
                        lifted_relation(a,b,degree,false,modulus,forced,{x,I(y)},table,out,maximum);
                });
            }
            if (pm==last) break;
            roots=lift_roots(roots,av,bv,degree,false,p,pm);
            pm*=p;
        }
    }
};

u64 fraction_second_modulus(u32 p,u32 q,unsigned exponent) {
    if (!q) return 1;
    if (p<2 || q<2 || p==q || !exponent || U(p)*q>UINT32_MAX)
        throw std::runtime_error("invalid powered continued-fraction primes");
    U second=capped_power(q,exponent,UINT64_MAX/p);
    if (!second) throw std::runtime_error("powered continued-fraction modulus exceeds 64 bits");
    return u64(second);
}

void power_convergents(const std::string& file,u64 seed,u64 count,unsigned degree,U maximum,Reporter& out,
                       u32 p=0,u32 q=0,unsigned exponent=0,u64 density=1) {
    if (p==1 || !density) throw std::runtime_error("invalid powered continued-fraction density");
    u64 second=fraction_second_modulus(p,q,exponent);
    const u32 forced=p ? p*(q ? q : 1) : 1;
    PoweredFractions fractions(degree,maximum,out);
    MappedEntries pool(file);
    U minimum_power=capped_power(16,degree,maximum);
    if (!minimum_power) return;
    U limit=std::min<U>(UINT64_MAX,maximum/minimum_power);
    std::vector<std::span<const Entry>> bands;
    auto first=pool.begin();
    for (U edge=10;edge/10<=limit && first!=pool.end();edge*=10) {
        auto last=std::upper_bound(first,pool.end(),std::min(limit,edge-1),
            [](U value,const Entry& entry){return value<entry.value;});
        if (last!=first) bands.emplace_back(first,last);
        first=last;
    }
    if (bands.empty()) return;
    Random rng{seed};
    auto draw=[&] {
        auto band=bands[rng.index(bands.size())];
        return band[rng.index(band.size())];
    };
    for (u64 i=0;i<count;++i) {
        Entry a=draw(),b=draw();
        if (std::gcd(a.radical,forced)!=1) continue;
        for (unsigned attempt=0;std::gcd(u64(a.radical)*forced,u64(b.radical))!=1 && attempt<8;++attempt) b=draw();
        fractions.search(a,b,p,q,second,density);
    }
}

template<class Low,class High>
void cross_entries(const Low& low,const High& high,u64 modulus,u64 mod_rad,Reporter& out,
                   const std::string& index_path={},U maximum=~U(0)) {
    if (low.size()>UINT32_MAX || modulus<3) throw std::runtime_error("unsupported cross pool");
    std::vector<Residue> values;
    values.reserve(low.size());
    FastRemainder remainder(modulus);
    for (const auto& e:low) {
        if (std::gcd<u64>(e.radical,mod_rad)!=1) continue;
        u64 rem=remainder(e.value);
        bool negative=rem>modulus/2;
        values.push_back({negative ? modulus-rem : rem,u32(&e-low.data()),negative});
    }
    if (values.empty()) return;
    sort_residues(values,modulus);
    size_t mask=64;
    while (mask<values.size()*24) mask*=2;
    std::vector<u64> filter(mask/64);
    --mask;
    for (const auto& entry:values) {
        u64 h=mix(entry.key)&mask;
        filter[h/64] |= u64(1)<<(h%64);
    }
    auto inspect=[&](const auto& e,bool from_gpu) {
        u64 rem=remainder(e.value);
        bool negative=rem>modulus/2;
        u64 key=negative ? modulus-rem : rem;
        u64 h=mix(key)&mask;
        if (!from_gpu && !(filter[h/64]>>(h%64)&1)) return;
        auto start=std::lower_bound(values.begin(),values.end(),key,
                                    [](const Residue& r,u64 value){return r.key<value;});
        for (;start!=values.end() && start->key==key;++start) {
            const auto& other=low[start->index];
            bool sum=negative!=start->negative;
            if (sum && e.value>maximum-other.value) continue;
            out.known(e.value,other.value,e.radical,other.radical,sum,modulus,mod_rad);
        }
    };
    if (index_path.empty()) {
        for (const auto& e:high) inspect(e,false);
    } else {
        std::ifstream indices(index_path,std::ios::binary);
        u32 index;
        while (indices.read(reinterpret_cast<char*>(&index),sizeof(index))) {
            if (index>=high.size()) throw std::runtime_error("invalid GPU candidate index");
            inspect(high.begin()[index],true);
        }
        if (!indices.eof()) throw std::runtime_error("cannot read GPU indices");
    }
}

void cross_residues(const std::string& low_path,const std::string& high_path,u64 modulus,u64 mod_rad,
                    Reporter& out,const std::string& index_path={}) {
    MappedEntries low(low_path),high(high_path);
    cross_entries(std::span(low.begin(),low.size()),std::span(high.begin(),high.size()),
                  modulus,mod_rad,out,index_path);
}

struct ScaledEntry { U value; u64 radical; };

std::vector<ScaledEntry> scale_coefficients(const MappedEntries& coefficients,Entry anchor,U maximum,u32 other_radical) {
    std::vector<ScaledEntry> result;
    U cap=maximum/anchor.value;
    for (const Entry& e:coefficients) {
        if (e.value>cap) break;
        if (std::gcd(e.radical,other_radical)!=1) continue;
        result.push_back({e.value*anchor.value,std::lcm<u64>(e.radical,anchor.radical)});
    }
    return result;
}

void anchored_cross(const std::string& file,Entry a,Entry b,u64 modulus,u32 modulus_rad,U maximum,Reporter& out) {
    if (!a.value || !b.value || !a.radical || !b.radical || !modulus_rad || maximum<=out.floor || modulus<3)
        throw std::runtime_error("invalid anchored collision parameters");
    if (std::gcd(a.radical,b.radical)!=1 || std::gcd(a.radical,modulus_rad)!=1 ||
        std::gcd(b.radical,modulus_rad)!=1) return;
    MappedEntries coefficients(file);
    auto left=scale_coefficients(coefficients,a,maximum,b.radical);
    auto right=scale_coefficients(coefficients,b,maximum,a.radical);
    if (left.size()>right.size()) left.swap(right);
    cross_entries(left,right,modulus,modulus_rad,out,{},maximum);
}

void anchored_sweep(const std::string& file,u64 seed,u32 pairs,u32 moduli,U maximum,Reporter& out) {
    if (maximum<=out.floor || maximum>(U(1)<<124))
        throw std::runtime_error("invalid anchored sweep size");
    MappedEntries coefficients(file);
    Random rng{seed};
    auto ps=primes(991);
    long double digits=std::log10((long double)maximum);
    auto choose_prime=[&] {return ps[rng.index(rng.index(3)==0 ? ps.size() : 24)];};
    auto exponent=[](u32 p,long double size) {
        return unsigned(std::max(2L,std::lround(size/std::log10((long double)p))));
    };
    for (u32 i=0;i<pairs;++i) {
        u32 p=choose_prime(),q=choose_prime(),s=choose_prime();
        if (p==q || p==s || q==s) continue;
        bool add_prime=i%3==0;
        u64 shared=add_prime ? u64(s)*s : 1;
        Entry a{capped_power(p,exponent(p,digits-3.5L-rng.index(85)/10.0L),maximum/shared)*shared,
                add_prime ? p*s : p};
        Entry b{capped_power(q,exponent(q,digits-3.5L-rng.index(93)/10.0L),maximum),q};
        if (!a.value || !b.value) continue;
        auto left=scale_coefficients(coefficients,a,maximum,b.radical);
        auto right=scale_coefficients(coefficients,b,maximum,a.radical);
        if (left.size()>right.size()) left.swap(right);
        if (left.size()<25) continue;
        long double volume=std::log10((long double)left.size()*right.size());
        for (u32 attempt=0;attempt<moduli;++attempt) {
            u32 r=choose_prime(),t=choose_prime();
            u64 pair_rad=u64(a.radical)*b.radical;
            if (pair_rad%r==0 || pair_rad%t==0 || r==t) continue;
            long double target=std::max(5.5L,volume-1.7L-rng.index(29)/10.0L);
            bool mixed=attempt%3!=0;
            long double split=mixed ? .30L+rng.index(41)/100.0L : 1;
            u64 first=u64(capped_power(r,exponent(r,target*split),UINT64_MAX));
            if (!first) continue;
            u64 second=mixed ? u64(capped_power(t,exponent(t,target*(1-split)),UINT64_MAX/first)) : 1;
            if (second) cross_entries(left,right,first*second,mixed ? u64(r)*t : r,out,{},maximum);
        }
    }
}

void write_radicals(const std::string& path,u32 cap) {
    auto table=radical_table(cap);
    std::ofstream out(path,std::ios::binary);
    out.write(reinterpret_cast<const char*>(table.data()),4*table.size());
    if (!out) throw std::runtime_error("cannot write radical table");
}

class MappedRadicals {
    const u32* table=nullptr;
    size_t length=0;

public:
    explicit MappedRadicals(const std::string& path) {
        int fd=open(path.c_str(),O_RDONLY);
        if (fd<0) throw std::runtime_error("cannot open " + path);
        struct stat file{};
        if (fstat(fd,&file)!=0 || file.st_size<=4 || file.st_size%4) {
            close(fd);
            throw std::runtime_error("invalid radical table");
        }
        length=file.st_size;
        void* address=mmap(nullptr,length,PROT_READ,MAP_SHARED,fd,0);
        close(fd);
        if (address==MAP_FAILED) throw std::runtime_error("cannot map radical table");
        table=static_cast<const u32*>(address);
    }
    MappedRadicals(const MappedRadicals&)=delete;
    MappedRadicals& operator=(const MappedRadicals&)=delete;
    ~MappedRadicals() { munmap(const_cast<u32*>(table),length); }
    u32 operator[](size_t index) const { return table[index]; }
    size_t maximum() const { return length/4-1; }
};

U wide_modular_product(U a,u64 b,U modulus) {
    if (!b || a<=~U(0)/b) return a*b%modulus;
    U result=0;
    while (b) {
        if (b&1) result=(result+a)%modulus;
        b>>=1;
        if (b) a=(a+a)%modulus;
    }
    return result;
}

void anchored_gap(const std::string& radical_file,Entry a,Entry b,u64 modulus,u32 modulus_rad,
                  U maximum,U gap,u32 coefficient_cap,Reporter& out) {
    if (a.value<2 || b.value<2 || !a.radical || !b.radical || modulus<2 || !modulus_rad ||
        maximum<=out.floor || maximum>(U(1)<<120) || !gap || gap>maximum || !coefficient_cap)
        throw std::runtime_error("invalid anchored gap search");
    if (a.value>b.value) std::swap(a,b);
    if (b.value>maximum || std::gcd(a.radical,b.radical)!=1 ||
        std::gcd(a.radical,modulus_rad)!=1 || std::gcd(b.radical,modulus_rad)!=1) return;
    const U xcap=std::min<U>(coefficient_cap,maximum/a.value);
    const U ycap=std::min<U>(coefficient_cap,maximum/b.value);
    const U ystart=out.floor>gap ? (out.floor-gap)/b.value+1 : 1;
    const U dcap=gap/modulus;
    if (!dcap || ystart>ycap) return;
    if (dcap>(U(1)<<122)/ycap) throw std::runtime_error("anchored gap lattice exceeds coordinate bounds");
    U inverse=modular_inverse(b.value%a.value,a.value);
    if (!inverse) return;
    U step=wide_modular_product(inverse,modulus,a.value);
    MappedRadicals radicals(radical_file);
    auto radical=[&](u64 value) -> U {
        if (value<=radicals.maximum()) return u64(radicals[value]);
        return out.factor_remaining ? factored_radical(value,out.divisors) : lifted_radical(value,out.divisors);
    };
    for (I sign:{-1,1}) {
        U residue=sign>0 && step ? a.value-step : step;
        // By + sign*modulus*d = Ax, so (d,y) lies in this lattice.
        Basis prior{0,I(a.value)},current{1,I(residue)};
        while (current.y>I(ycap)) {
            I q=prior.y/current.y;
            Basis next{prior.x-q*current.x,prior.y-q*current.y};
            prior=current;
            current=next;
        }
        // The Euclidean remainders have opposite signs in their first
        // coordinates, so their determinant products are bounded by a.value.
        lattice_box(current,prior,I(dcap),I(ycap),[&](Basis point) {
            U by=b.value*U(point.y);
            I left=I(by)+sign*I(U(point.x)*modulus);
            if (left<=0 || U(left)>maximum || std::max(U(left),by)<=out.floor) return;
            U ax=U(left);
            if (ax%a.value) throw std::runtime_error("anchored gap lattice constraint failed");
            U x=ax/a.value,y=U(point.y);
            if (x>xcap || gcd(x,y)!=1 || gcd(x,b.radical)!=1 || gcd(y,a.radical)!=1) return;
            U r=radical(u64(x)),s=radical(u64(y));
            U rx=r*(a.radical/gcd(r,a.radical)),ry=s*(b.radical/gcd(s,b.radical));
            out.known(ax,by,rx,ry,false,modulus,modulus_rad);
        },1,I(ystart));
    }
}

void modular_line(const std::string& file,const std::string& radical_file,U anchor,u32 anchor_rad,u64 modulus,
                  u32 modulus_rad,u32 coefficient_cap,u64 begin,u64 end,Reporter& out) {
    MappedEntries targets(file);
    MappedRadicals radicals(radical_file);
    if (!anchor || modulus<3 || !anchor_rad || !modulus_rad ||
        std::gcd(anchor_rad,modulus_rad)!=1) throw std::runtime_error("invalid modular line");
    u64 inverse=invert(anchor%modulus,modulus);
    if (!inverse) throw std::runtime_error("line anchor is not a unit modulo the forced term");
    end=std::min<u64>(end,targets.size());
    FastRemainder remainder(modulus);
    coefficient_cap=std::min<size_t>(coefficient_cap,radicals.maximum());
    if (anchor > (U(1)<<124)/std::max(1u,coefficient_cap)) throw std::runtime_error("anchor out of range");
    for (u64 i=begin;i<end;++i) {
        Entry b=targets.begin()[i];
        if (std::gcd<u64>(b.radical,u64(anchor_rad)*modulus_rad)!=1) continue;
        u64 residue=remainder(U(remainder(b.value))*inverse);
        u64 upper=coefficient_cap;
        if (b.value/anchor<upper) upper=u64(b.value/anchor);
        if (!upper) continue;
        auto try_residue = [&](u64 first,bool sum) {
            for (u64 coefficient=first;coefficient<=upper;) {
                U value=anchor*coefficient;
                u64 rad=std::lcm<u64>(anchor_rad,radicals[coefficient]);
                out.known(value,b.value,rad,b.radical,sum,modulus,modulus_rad);
                if (modulus>upper-coefficient) break;
                coefficient+=modulus;
            }
        };
        try_residue(modulus-residue,true);
        try_residue(residue ? residue : modulus,false);
    }
}

I int_power(I base,unsigned exponent) {
    I result=1;
    while (exponent--) result*=base;
    return result;
}

u64 choose_small(unsigned n,unsigned k) {
    u64 value=1;
    for (unsigned i=0;i<k;++i) value=value*(n-i)/(i+1);
    return value;
}

I partial_binomial(I x,I y,unsigned first,unsigned second) {
    I result=0;
    for (unsigned k=0;k<second;++k)
        result+=I(choose_small(first+k-1,k))*int_power(x,second-1-k)*int_power(y,k);
    return result;
}

U polynomial_radical(U n,const std::vector<Divisor>& divisors) {
    if (n<=UINT64_MAX) return lifted_radical(u64(n),divisors);
    U rad=1;
    for (const auto& d:divisors) {
        if (!d.divides(n)) continue;
        rad*=d.value;
        do n=d.quotient(n); while (d.divides(n));
    }
    return rad*upper_radical(n,{},std::nextafter((long double)n,0.0L));
}

void belyi(const std::string& input,u64 first,u64 end,unsigned degree,Reporter& out) {
    std::ifstream file(input,std::ios::binary);
    file.seekg(first*16);
    for (u64 index=first;index<end;++index) {
        std::array<u64,2> row{};
        if (!file.read(reinterpret_cast<char*>(row.data()),16)) break;
        I c=row[0],a=row[1],b=c-a;
        if (!a || a>b || !capped_power(U(c),degree,U(1)<<115)) continue;
        U rad=lifted_radical(u64(a),out.divisors)*lifted_radical(u64(b),out.divisors)*
              lifted_radical(u64(c),out.divisors);
        for (auto [x,y]:std::array<Basis,6>{{{c,a},{c,b},{b,-a},{a,-b},{a,c},{b,c}}}) {
            I z=x-y;
            for (unsigned m=2;m<=degree-1;++m) {
                unsigned n=degree+1-m;
                if (n<2 || (x==c && m>n)) continue;
                I f=partial_binomial(x,y,m,n);
                I g=partial_binomial(x,z,n,m);
                if (!f || !g) continue;
                I l=int_power(z,m)*f,r=int_power(y,n)*g,h=int_power(x,degree);
                if (l+r!=h) throw std::runtime_error("binomial identity check failed");
                std::array<U,3> values{magnitude(l),magnitude(r),magnitude(h)};
                std::sort(values.begin(),values.end());
                U divisor=gcd(values[0],values[1]);
                U final_c=values[2]/divisor;
                if (final_c<=out.floor) continue;
                ++out.considered;
                U test_rad=rad;
                for (I value:{f,g}) {
                    U part=polynomial_radical(magnitude(value),out.divisors);
                    part/=gcd(test_rad,part);
                    if (test_rad>(U(1)<<124)/part) {
                        test_rad=0;
                        break;
                    }
                    test_rad*=part;
                }
                if (!test_rad) continue;
                out.exact(values[0]/divisor,values[1]/divisor,final_c,test_rad);
            }
        }
    }
}

struct ForcedPrimePower { u64 power; u32 prime; };

void cubic_candidate(Basis coefficients,const std::array<ForcedPrimePower,5>& forced,Reporter& out) {
    if (!coefficients.x || !coefficients.y ||
        magnitude(coefficients.x)>(U(1)<<37)/forced[0].power ||
        magnitude(coefficients.y)>(U(1)<<37)/forced[1].power) return;
    I x=coefficients.x*forced[0].power,y=coefficients.y*forced[1].power;
    if (gcd(magnitude(x),magnitude(y))!=1) return;
    std::array<I,5> forms{x,y,x-y,x+2*y,3*x-2*y};
    if (std::any_of(forms.begin(),forms.end(),[](I value){return value==0;})) return;
    I l=forms[2]*forms[2]*forms[3];
    I r=y*y*forms[4];
    I h=x*x*x;
    std::array<U,3> terms{magnitude(l),magnitude(r),magnitude(h)};
    std::sort(terms.begin(),terms.end());
    U divisor=gcd(terms[0],terms[1]);
    if (terms[2]/divisor<=out.floor) return;
    ++out.considered;
    for (U& value:terms) value/=divisor;
    U radical=1;
    for (unsigned i=0;i<forms.size();++i) {
        U value=magnitude(forms[i]);
        if (value%forced[i].power) throw std::runtime_error("cubic CRT constraint failed");
        value/=forced[i].power;
        while (value%forced[i].prime==0) value/=forced[i].prime;
        U bound=U(forced[i].prime)*lifted_radical(u64(value),out.divisors);
        U supported=1;
        for (U term:terms) {
            U factor=gcd(term,bound);
            supported*=factor/gcd(supported,factor);
        }
        U next=supported/gcd(radical,supported);
        if (radical>(U(1)<<124)/next) return;
        radical*=next;
    }
    out.exact(terms[0],terms[1],terms[2],radical);
}

void cubic_crt(u64 seed,u64 count,unsigned width,Reporter& out) {
    Random rng{seed};
    auto ps=primes(251);
    constexpr unsigned coefficients[3][2]={{1,1},{1,2},{3,2}};
    for (u64 i=0;i<count;++i) {
        std::array<ForcedPrimePower,5> forced{};
        for (auto& item:forced) {
            u32 p;
            do {
                p=ps[rng.index(rng.index(3)==0 ? ps.size() : 14)];
            } while (std::any_of(forced.begin(),forced.end(),[&](ForcedPrimePower f){return f.prime==p;}));
            unsigned exponent=2+rng.index(8);
            item={u64(capped_power(p,exponent,3000000000ULL)),p};
        }
        if (std::any_of(forced.begin(),forced.end(),[](ForcedPrimePower f){return f.power==0;})) continue;
        U determinant=1;
        for (ForcedPrimePower f:forced) {
            determinant*=f.power;
            if (determinant>(U(1)<<83)) break;
        }
        if (determinant<(U(1)<<34) || determinant>(U(1)<<83)) continue;
        u64 modulus=1,residue=0;
        bool valid=true;
        for (unsigned j=0;j<3;++j) {
            auto mod=forced[j+2].power;
            if (modulus>UINT64_MAX/mod) {
                valid=false;
                break;
            }
            u64 inverse=invert((U(coefficients[j][0])*forced[0].power)%mod,mod);
            if (!inverse) {
                valid=false;
                break;
            }
            u64 next=U(inverse)*coefficients[j][1]*forced[1].power%mod;
            if (j==1 && next) next=mod-next;
            u64 rem=residue%mod;
            u64 delta=next>=rem ? next-rem : mod-(rem-next);
            u64 step=U(delta)*invert(modulus%mod,mod)%mod;
            residue+=modulus*step;
            modulus*=mod;
        }
        if (!valid) continue;
        I x=residue;
        if (residue>modulus/2) x-=modulus;
        long double wx=forced[0].power, wy=forced[1].power, penalty=0;
        switch (rng.index(4)) {
            case 1: wy=-wy; penalty=18; break;
            case 2: wy*=2; penalty=18; break;
            case 3: wx*=3; wy*=-2; penalty=18; break;
            default: break;
        }
        auto [u,v]=reduce({I(modulus),0},{x,1},wx,wy,penalty);
        cubic_candidate(u,forced,out);
        for (I j=1;j<=width;++j)
            for (I k=-I(width);k<=width;++k)
                if (gcd(magnitude(j),magnitude(k))==1)
                    cubic_candidate({k*u.x+j*v.x,k*u.y+j*v.y},forced,out);
    }
}

void pair_variants(const std::string& first,const std::string& second,u64 begin,u64 end,Reporter& out) {
    auto rows=load(first,begin,end);
    MappedEntries columns(second);
    for (Entry a:rows) {
        for (const Entry& b:columns) {
            out.check(a,b,false);
            out.check(a,b,true);
        }
    }
}

void rounding(const std::string& file,const std::string& radical_file,U divisor,u32 divisor_rad,u32 width,
              u64 lo,u64 hi,Reporter& out) {
    if (!divisor_rad || !divisor || !width) throw std::runtime_error("invalid rounding parameters");
    MappedEntries pool(file);
    MappedRadicals radicals(radical_file);
    hi=std::min<u64>(hi,pool.size());
    for (u64 i=lo;i<hi;++i) {
        Entry x=pool.begin()[i];
        if (std::max(divisor,x.value*2)<=out.floor || std::gcd(x.radical,divisor_rad)!=1) continue;
        U center=x.value/divisor;
        if (!center || center>UINT64_MAX-width) continue;
        u64 start=center>width ? u64(center)-width+1 : 1;
        for (u64 k=start;k<=center+width;++k) {
            if (std::gcd<u64>(k,x.radical)!=1) continue;
            U krad=k<=radicals.maximum() ? radicals[k] : lifted_radical(k,out.divisors);
            U rr=divisor_rad*(krad/gcd(krad,divisor_rad));
            U y=divisor*k;
            out.known(x.value,y,x.radical,rr,false);
        }
    }
}

void surd_candidate(Entry pbase,Entry qbase,U x,U y,const std::vector<u32>& table,Reporter& out) {
    if (!x || !y || x>UINT64_MAX || y>UINT64_MAX ||
        x>((U(1)<<124)/x)/qbase.value || y>((U(1)<<124)/y)/pbase.value) return;
    U left=qbase.value*x*x,right=pbase.value*y*y;
    U large=std::max(left,right);
    if (large<=out.floor || left==right) return;
    U common=gcd(left,right);
    U c=large/common;
    if (c<=out.floor) return;
    ++out.considered;
    U rx=qbase.radical*(combined_rad({x,1},x,table,out));
    U ry=pbase.radical*(combined_rad({y,1},y,table,out));
    rx/=gcd(qbase.radical,rx/qbase.radical);
    ry/=gcd(pbase.radical,ry/pbase.radical);
    rx=gcd(left/common,rx);
    ry=gcd(right/common,ry);
    U residual=(large-std::min(left,right))/common;
    long double target=std::pow((double)c,1/out.min_quality)/((double)rx*(double)ry);
    if (target<1) return;
    U remaining=upper_radical(residual,out.divisors,target);
    if ((long double)remaining>target) return;
    out.exact(std::min(left,right)/common,residual,c,rx*ry*remaining);
}

void surd_convergents(Entry p,Entry q,const std::vector<u32>& table,Reporter& out) {
    if (p.value>(U(1)<<116)/q.value || std::gcd(p.radical,q.radical)!=1) return;
    U d=p.value*q.value;
    U root=root_floor(d,2);
    if (root*root==d) return;
    I m=0;
    U denominator=q.value;
    U x0=0,y0=1,x1=1,y1=0;
    for (unsigned step=0;step<110;++step) {
        U a=U(I(root)+m)/denominator;
        if (a>UINT64_MAX || x1>UINT64_MAX || y1>UINT64_MAX) break;
        U x=a*x1+x0,y=a*y1+y0;
        surd_candidate(p,q,x,y,table,out);
        if (a>=3) {
            surd_candidate(p,q,x-x1,y-y1,table,out);
            if (a>=8) {
                surd_candidate(p,q,(a/2)*x1+x0,(a/2)*y1+y0,table,out);
                for (u64 mod:{16,27,125,343,256,729}) {
                    u64 inverse=invert(x1%mod,mod);
                    if (!inverse) continue;
                    u64 residue=U(mod-(x0%mod))*inverse%mod;
                    if (residue<a) {
                        U coefficient=a-1-((a-1-residue)%mod);
                        if (coefficient>0)
                            surd_candidate(p,q,coefficient*x1+x0,coefficient*y1+y0,table,out);
                    }
                }
            }
        }
        m=I(a*denominator)-m;
        U square=magnitude(m)*magnitude(m);
        if (square>=d) break;
        denominator=(d-square)/denominator;
        if (!denominator) break;
        x0=x1; y0=y1; x1=x; y1=y;
    }
}

void surd_sweep(const std::string& file,u64 seed,u64 count,unsigned variant,Reporter& out) {
    auto table=radical_table(1000000);
    if (variant==0) {
        for (u64 n=seed;n<seed+count;++n) {
            u32 rad=n<table.size() ? table[n] : u32(lifted_radical(n,out.divisors));
            surd_convergents({n,rad},{1,1},table,out);
        }
    } else {
        auto pool=load(file);
        if (pool.empty()) throw std::runtime_error("empty surd pool");
        Supports supports(pool,U(1)<<70);
        Random rng{seed};
        for (u64 i=0;i<count;++i) {
            Entry p=supports.draw(rng);
            Entry q=supports.compatible(rng,p.radical);
            if (!q.value) continue;
            if (variant==2 && i%4==0) q={1,1};
            surd_convergents(p,q,table,out);
        }
    }
}

void mixed_lattice(const std::string& pool_file,u64 seed,u64 count,unsigned width,Reporter& out) {
    auto pool=load(pool_file);
    auto table=radical_table(1000000);
    Supports bases(pool,(U(1)<<92));
    const auto ps=primes(9701);
    std::vector<Entry> moduli;
    for (u32 p:ps) {
        U value=U(p)*p;
        while (value<=UINT64_MAX) {
            if (value>1000000000000ULL) moduli.push_back({value,p});
            value*=p;
        }
    }
    Random random{seed};
    for (u64 i=0;i<count;++i) {
        Entry a=bases.draw(random);
        Entry b=bases.compatible(random,a.radical);
        if (!b.value) continue;
        Entry c=moduli[random.index(moduli.size())];
        if (std::gcd<u64>(c.radical,u64(a.radical)*b.radical)!=1) continue;
        u64 m=c.value;
        u64 inv=invert(a.value%m,m);
        if (!inv) continue;
        u64 rem=U(m-b.value%m)*inv%m;
        I offset=rem;
        if (rem>m/2) offset-=m;
        long double ma=1,mb=1,w=0;
        if (i%3!=0) {
            long double top=std::max((long double)a.value,(long double)b.value);
            ma=a.value/top;
            mb=b.value/top;
            if (std::min(ma,mb)<1e-7L) continue;
            w=i%3==1 ? 3 : 48;
        }
        auto [u,v]=reduce({I(m),0},{offset,1},ma,mb,w);
        weighted_relation(a,b,u.x,u.y,m,c.radical,table,out);
        for (I j=1;j<=width;++j)
            for (I k=-I(width);k<=width;++k)
                if (gcd(magnitude(j),magnitude(k))==1)
                    weighted_relation(a,b,k*u.x+j*v.x,k*u.y+j*v.y,m,c.radical,table,out);
    }
}

bool miller_rabin_64(u64 n) {
    if (n<4) return n==2 || n==3;
    if (!(n&1)) return false;
    u64 d=n-1;
    unsigned s=__builtin_ctzll(d);
    d>>=s;
    FastRemainder remainder(n);
    for (u64 base:{2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL}) {
        base%=n;
        if (!base) continue;
        u64 exponent=d,x=1;
        while (exponent) {
            if (exponent&1) x=remainder(U(x)*base);
            exponent>>=1;
            if (exponent) base=remainder(U(base)*base);
        }
        if (x==1 || x==n-1) continue;
        bool pass=false;
        for (unsigned i=1;i<s;++i) {
            x=remainder(U(x)*x);
            if (x==n-1) {
                pass=true;
                break;
            }
        }
        if (!pass) return false;
    }
    return true;
}

u64 rho_factor(u64 n) {
    FastRemainder remainder(n);
    Random gen{n^38111513151ULL};
    constexpr u64 limit=16000;
    for (unsigned attempt=0;attempt<3;++attempt) {
        u64 k=gen.index(n-1)+1;
        u64 y=gen.index(n-1)+1;
        auto advance=[&](u64 x){return remainder(U(x)*x+k);};
        u64 factor=1,anchor=0,last=0;
        u64 tested=0;
        for (u64 span=1;span<limit && factor==1 && tested<limit;span*=2) {
            anchor=y;
            for (u64 i=0;i<span;++i) y=advance(y);
            for (u64 done=0;done<span && factor==1;done+=32) {
                last=y;
                u64 product=1;
                u64 batch=std::min<u64>(span-done,32);
                for (u64 i=0;i<batch;++i) {
                    y=advance(y);
                    u64 delta=anchor>y ? anchor-y : y-anchor;
                    product=remainder(U(product)*delta);
                }
                factor=std::gcd(product,n);
                tested+=batch;
            }
        }
        if (factor==n) {
            for (unsigned i=0;i<32;++i) {
                last=advance(last);
                factor=std::gcd(anchor>last ? anchor-last : last-anchor,n);
                if (factor!=1) break;
            }
        }
        if (1<factor && factor<n) return factor;
    }
    return n;
}

u64 hard_radical(u64 n) {
    if (n<=2 || miller_rabin_64(n)) return n;
    u64 square=u64(root_floor(n,2));
    if (square*square==n) return hard_radical(square);
    u64 factor=rho_factor(n);
    if (factor==n) return n;
    return std::lcm(hard_radical(factor),hard_radical(n/factor));
}

u64 factored_radical(u64 value,const std::vector<Divisor>& divisors) {
    U n=value,radical=1;
    for (const auto& d:divisors) {
        if (U(d.value)*d.value>n) return u64(radical*n);
        if (!d.divides(n)) continue;
        radical*=d.value;
        do n=d.quotient(n); while (d.divides(n));
    }
    return u64(radical*hard_radical(u64(n)));
}

void square_crt_cell(const std::array<Entry,4>& forced,U maximum,u32 density,Reporter& out) {
    if (maximum<=out.floor || maximum>(U(1)<<118) || !density) return;
    U bound=2*root_floor(maximum,2);
    U radical=1;
    for (const Entry& f:forced) {
        if (!f.value || f.value>bound || !f.radical || radical>~U(0)/f.radical || gcd(radical,f.radical)!=1) return;
        radical*=f.radical;
    }
    if (radical&1) {
        if (radical>~U(0)/2) return;
        radical*=2;
    }
    u64 minus=forced[2].value,plus=forced[3].value;
    if (minus<2 || plus<2 || minus>UINT64_MAX/plus) return;
    u64 inv_minus=invert(forced[0].value%minus,minus),inv_plus=invert(forced[0].value%plus,plus);
    u64 inverse=invert(minus%plus,plus);
    if (!inv_minus || !inv_plus || !inverse) return;
    u64 r=U(inv_minus)*(forced[1].value%minus)%minus;
    u64 s=U(inv_plus)*(forced[1].value%plus)%plus;
    u64 modulus=minus*plus;
    I xmax=bound/forced[0].value,ymax=bound/forced[1].value;
    if (U(xmax)*ymax>U(modulus)*density) return;
    u64 residue=join_roots(r,s ? plus-s : 0,minus,plus,inverse);
    I offset=residue;
    if (residue>modulus/2) offset-=modulus;
    auto [u,v]=reduce({I(modulus),0},{offset,1},ymax,xmax,0);
    lattice_box(u,v,xmax,ymax,[&](Basis point) {
        u64 x=point.x*forced[0].value,y=point.y*forced[1].value;
        if (x==y || std::gcd(x,y)!=1) return;
        u64 difference=x>y ? x-y : y-x;
        u64 total=x+y;
        // (x-y)^2 + 4xy = (x+y)^2, with a common factor of four for odd x,y.
        u64 divisor=(x&y&1) ? 2 : 1;
        U c=U(total/divisor)*(total/divisor);
        if (c<=out.floor || c>maximum) return;
        ++out.considered;
        long double allowed=std::pow((long double)c,1.0L/out.min_quality);
        if (radical>allowed) return;
        std::array<u64,4> rest{x,y,difference,total};
        for (unsigned i=0;i<rest.size();++i) {
            if (rest[i]%forced[i].value) throw std::runtime_error("square CRT constraint failed");
            rest[i]/=forced[i].value;
            u64 shared;
            while ((shared=std::gcd(rest[i],u64(forced[i].radical)))>1) rest[i]/=shared;
            rest[i]>>=std::countr_zero(rest[i]);
        }
        std::sort(rest.begin(),rest.end());
        U rad=radical;
        for (u64 value:rest) {
            u64 part=factored_radical(value,out.divisors);
            if ((long double)part>allowed/(long double)rad || rad>~U(0)/part) return;
            rad*=part;
        }
        U a=U(difference/divisor)*(difference/divisor);
        out.exact(a,c-a,c,rad);
    });
}

void square_crt_sweep(const std::string& file,u64 seed,u64 count,U maximum,u32 density,Reporter& out) {
    if (maximum<=out.floor || maximum>(U(1)<<118) || !density)
        throw std::runtime_error("invalid square CRT bounds");
    MappedEntries pool(file);
    Random rng{seed};
    auto small_primes=primes(991);
    long double height=std::log10((long double)maximum)/2;
    U bound=2*root_floor(maximum,2);
    for (u64 trial=0;trial<count;++trial) {
        std::array<unsigned,4> weights{};
        unsigned total_weight=0;
        for (unsigned& weight:weights) {
            weight=3+rng.index(24);
            total_weight+=weight;
        }
        long double determinant=2*height+(I(rng.index(69))-27)/12.0L;
        std::array<Entry,4> forced{};
        U used=1;
        for (unsigned i=0;i<forced.size();++i) {
            long double digits=std::min(height-.2L,determinant*weights[i]/total_weight);
            U low=U(std::pow(10.0L,std::max(.3L,digits-.35L)));
            U high=U(std::pow(10.0L,digits+.35L));
            auto start=std::lower_bound(pool.begin(),pool.end(),low,
                [](const Entry& e,U value){return e.value<value;});
            auto end=std::upper_bound(start,pool.end(),high,
                [](U value,const Entry& e){return value<e.value;});
            for (unsigned retry=0;retry<12;++retry) {
                Entry option{};
                if (start!=end && rng.index(3)) {
                    option=start[rng.index(end-start)];
                } else {
                    u32 p=small_primes[rng.index(rng.index(3) ? 24 : small_primes.size())];
                    unsigned exponent=std::max(2L,std::lround(digits/std::log10((long double)p)));
                    option={capped_power(p,exponent,bound),p};
                }
                if (option.value>=2 && option.value<=bound && gcd(used,option.radical)==1) {
                    forced[i]=option;
                    used*=option.radical;
                    break;
                }
            }
            if (!forced[i].value) break;
        }
        if (forced.back().value) square_crt_cell(forced,maximum,density,out);
    }
}

void square_crt_batch(const std::string& file,u64 begin,u64 end,U maximum,u32 density,Reporter& out) {
    MappedEntries cells(file);
    if (cells.size()%4) throw std::runtime_error("incomplete square CRT cell");
    end=std::min<u64>(end,cells.size()/4);
    for (u64 i=begin;i<end;++i) {
        const Entry* row=cells.begin()+4*i;
        square_crt_cell({row[0],row[1],row[2],row[3]},maximum,density,out);
    }
}

U power_radical_under(U n,U cap) {
    if (n<=cap) return n;
    const mp_limb_t limbs[]={mp_limb_t(n),mp_limb_t(n>>64)};
    __mpz_struct operand;
    if (!mpz_perfect_power_p(mpz_roinit_n(&operand,limbs,limbs[1]?2:1))) return 0;
    for (u32 exponent:std::array<u32,31>{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,
                                         59,61,67,71,73,79,83,89,97,101,103,107,109,113,127}) {
        if ((n>>(exponent-1))<=1) break;
        U base=root_floor(n,exponent);
        if (capped_power(base,exponent,n)==n) return power_radical_under(base,cap);
    }
    return 0;
}

bool prime_power_possible(U n,u64 cap,u32 first_prime) {
    if (first_prime>cap) return false;
    u64 high=n>>64;
    unsigned size=high ? 64+std::bit_width(high) : std::bit_width(u64(n));
    // If n = p^e, compare the bit lengths of n and the bounds on p.
    unsigned least=std::max(2u,unsigned((size-1)/std::bit_width(cap)+1));
    unsigned most=(size-1)/(std::bit_width(first_prime)-1);
    if (least>most) return false;
    if (most>=16) return true;

    // These small moduli distinguish squares, cubes and fifth powers.
    constexpr unsigned modulus=9*5*7*13;
    static constexpr auto masks=[] {
        std::array<uint16_t,modulus> result{};
        for (unsigned base=0;base<modulus;++base) {
            unsigned residue=base;
            for (unsigned exponent=2;exponent<=15;++exponent) {
                residue=residue*base%modulus;
                result[residue]|=1u<<exponent;
            }
        }
        return result;
    }();
    unsigned exponents=(2u<<most)-(1u<<least);
    return masks[n%modulus]&exponents;
}

// Compare the next prime directly with both bounds. Once p^3 exceeds n,
// at most two prime factors remain, including multiplicity. Once p^2
// exceeds the budget, at most one distinct prime can remain.
constexpr U unresolved_radical=~U(0);

U bounded_factor(U n,U allowed,const std::vector<Divisor>& divisors,bool allow_incomplete=false) {
    U radical=1;
    if (n<=allowed) return n;
    if (!allowed) return 0;
    for (const auto& d:divisors) {
        u64 square=u64(d.value)*d.value;
        if (U(square)*d.value>n) {
            U root=root_floor(n,2);
            return root<=allowed && root*root==n ? radical*root : 0;
        }
        if (square>allowed) {
            if (!prime_power_possible(n,u64(allowed),d.value)) return 0;
            return radical*power_radical_under(n,allowed);
        }
        if (!d.divides(n)) continue;
        radical*=d.value;
        allowed/=d.value;
        do n=d.quotient(n); while (d.divides(n));
        if (n<=allowed) return radical*n;
        if (!allowed) return 0;
    }
    if (allow_incomplete) return unresolved_radical;
    throw std::runtime_error("insufficient prime table for exact radical bound");
}

U exact_radical_limit(U c) {
    if (!c) return 0;
    mpz_t value;
    mpz_init(value);
    const mp_limb_t limbs[]={mp_limb_t(c),mp_limb_t(c>>64)};
    mpz_import(value,2,-1,sizeof(mp_limb_t),0,0,limbs);
    mpz_mul(value,value,value);
    mpz_sub_ui(value,value,1);
    mpz_root(value,value,3);
    mp_limb_t limit[2]{};
    if (mpz_fits_ulong_p(value)) limit[0]=mpz_get_ui(value);
    else mpz_export(limit,nullptr,-1,sizeof(mp_limb_t),0,0,value);
    mpz_clear(value);
    return (U(limit[1])<<64)|limit[0];
}

u64 exact_threshold(U c) {
    U threshold=exact_radical_limit(c);
    if (threshold>UINT64_MAX) throw std::runtime_error("unsupported exact threshold size");
    return threshold;
}

U exact_radical_under(U n,U allowed,std::vector<Divisor>& divisors) {
    while (true) {
        U radical=bounded_factor(n,allowed,divisors,true);
        if (radical!=unresolved_radical) return radical;
        u32 last=divisors.empty() ? 1 : divisors.back().value;
        U limit=std::max<u64>(1024,u64(last)*2);
        if (limit>UINT32_MAX/2) throw std::runtime_error("exact radical prime cap is too large");
        divisors=divs(u32(limit));
    }
}

void exact_gap(const std::string& low_path,const std::string& high_path,U maximum,u64 defect,
               U maximum_gap,u64 begin,u64 end,Reporter& out) {
    if (maximum<=out.floor || !defect || !maximum_gap)
        throw std::runtime_error("invalid exact gap search bounds");
    MappedEntries low(low_path),high(high_path);
    end=std::min<u64>(end,high.size());
    if (begin>=end) return;
    U smallest=high.begin()[begin].value;
    U largest=std::min<U>(maximum,high.begin()[end-1].value);
    if (largest<=out.floor || smallest>largest) return;
    u64 threshold=exact_threshold(largest);
    U lower=smallest>maximum_gap ? smallest-maximum_gap : 1;
    auto begin_low=std::lower_bound(low.begin(),low.end(),lower,
        [](const Entry& entry,U value){return entry.value<value;});
    struct Item {
        const Entry* entry;
        u32 rest;
        unsigned mask;

        explicit Item(const Entry* e):entry(e),rest(e->radical),mask(0) {
            constexpr std::array<u32,8> small{2,3,5,7,11,13,17,19};
            for (unsigned i=0;i<small.size();++i) {
                if (rest%small[i]) continue;
                mask|=1u<<i;
                do rest/=small[i]; while (rest%small[i]==0);
            }
        }
    };
    std::array<std::vector<Item>,32> left,right;
    for (auto p=begin_low;p!=low.end() && p->value<largest;++p)
        if (p->radical) left[std::bit_width(p->radical)-1].emplace_back(p);
    for (u64 i=begin;i<end;++i) {
        const Entry* p=high.begin()+i;
        if (p->value>largest) break;
        if (p->value>out.floor && p->radical) right[std::bit_width(p->radical)-1].emplace_back(p);
    }

    auto divisors=out.divisors;
    for (unsigned i=0;i<left.size();++i) {
        const auto& bs=left[i];
        if (bs.empty()) continue;
        for (unsigned j=0;j<right.size();++j) {
            const auto& cs=right[j];
            u64 least_product=u64(1)<<(i+j);
            if (cs.empty() || least_product>threshold) continue;
            // Each bucket has a constant window, so its lower pointer only moves forward.
            U gap_limit=std::min(maximum_gap,U(defect)*(threshold/least_product));
            auto first=bs.begin();
            for (const Item& high:cs) {
                const Entry* c=high.entry;
                U first_value=c->value>gap_limit ? c->value-gap_limit : 1;
                while (first!=bs.end() && first->entry->value<first_value) ++first;
                for (auto it=first;it!=bs.end() && it->entry->value<c->value;++it) {
                    if ((it->mask&high.mask) || std::gcd(it->rest,high.rest)!=1) continue;
                    const Entry& b=*it->entry;
                    U a=c->value-b.value;
                    u64 known=u64(b.radical)*c->radical;
                    U broad=threshold/known;
                    if (a>U(defect)*broad) continue;
                    ++out.considered;
                    U r=exact_radical_under(a,broad,divisors);
                    if (!r) continue;
                    U tight=exact_threshold(c->value)/known;
                    if (r>tight) r=exact_radical_under(a,tight,divisors);
                    if (r) out.exact(a,b.value,c->value,r*known);
                }
            }
        }
    }
}

void exact_anchored_gap(const std::string& radical_file,Entry a,Entry b,u64 modulus,u32 modulus_rad,
                        U maximum,U gap,u32 coefficient_cap,Reporter& out) {
    if (a.value<2 || b.value<2 || !a.radical || !b.radical || modulus<2 || !modulus_rad ||
        maximum<=out.floor || maximum>(U(1)<<120) || !gap || gap>maximum || !coefficient_cap)
        throw std::runtime_error("invalid exact anchor gap");
    if (std::max(a.value,b.value)>maximum || gap<modulus || std::gcd(a.radical,b.radical)!=1 ||
        std::gcd(a.radical,modulus_rad)!=1 || std::gcd(b.radical,modulus_rad)!=1) return;
    U threshold=exact_radical_limit(maximum);
    U fixed=U(a.radical)*b.radical*modulus_rad;
    U allowance=threshold/fixed;
    if (!allowance) return;
    // The two radicals outside the anchors have product at most allowance.
    // At least one must be at most its square root.
    U cutoff=root_floor(allowance,2);
    MappedRadicals radicals(radical_file);
    if (coefficient_cap>radicals.maximum()) throw std::runtime_error("exact coefficient bound exceeds radical table");
    auto divisors=out.divisors;
    const FastRemainder remainder(modulus);
    for (bool reverse:{false,true}) {
        u64 inverse=invert(remainder(b.value),modulus);
        if (!inverse) return;
        u64 step=remainder(U(inverse)*remainder(a.value));
        u64 xcap=std::min<U>(coefficient_cap,maximum/a.value);
        u64 ycap=std::min<U>(coefficient_cap,maximum/b.value);
        u64 forbidden_x=u64(b.radical)*modulus_rad,forbidden_y=u64(a.radical)*modulus_rad;
        U bottom=out.floor>gap ? (out.floor-gap)/a.value+1 : 1;
        if (bottom<=xcap) for (u64 x=u64(bottom);x<=xcap;++x) {
            const u32 xr=radicals[x];
            u32 extra_x=xr/std::gcd(xr,a.radical);
            if (extra_x>cutoff || std::gcd(u64(xr),forbidden_x)!=1) continue;
            U ax=a.value*x;
            U ymin=ax>gap ? (ax-gap+b.value-1)/b.value : 1;
            U ymax=std::min<U>(ycap,(ax+gap)/b.value);
            if (ymin>ymax) continue;
            u64 residue=remainder(U(step)*x);
            u64 first=remainder(ymin);
            U y=ymin+(residue>=first ? residue-first : modulus-(first-residue));
            for (;y<=ymax;y+=modulus) {
                u32 yr=radicals[u64(y)];
                u32 extra_y=yr/std::gcd(yr,b.radical);
                if ((reverse && extra_y<=cutoff) || extra_y>allowance/extra_x ||
                    std::gcd(u64(yr),forbidden_y)!=1 || std::gcd(xr,yr)!=1) continue;
                U by=b.value*y,c=std::max(ax,by);
                if (ax==by || c<=out.floor) continue;
                ++out.considered;
                U difference=c-std::min(ax,by),quotient=difference/modulus,shared;
                while ((shared=gcd(quotient,modulus_rad))>1) quotient/=shared;
                U base=fixed*extra_x*extra_y;
                U r=exact_radical_under(quotient,threshold/base,divisors);
                if (!r) continue;
                U tight=exact_radical_limit(c)/base;
                if (r>tight) r=exact_radical_under(quotient,tight,divisors);
                if (r) out.exact(difference,c-difference,c,base*r);
            }
        }
        std::swap(a,b);
    }
}

void exact_small(const std::string& file,u64 lo,u64 hi,u32 from,u32 to,u32 min_a_rad,u32 min_c_rad,
                 U max_c,Reporter& out) {
    MappedEntries pool(file);
    auto table=radical_table(to);
    std::vector<Entry> as;
    for (u32 a=from;a<=to;++a)
        if (table[a]>=min_a_rad) as.push_back({a,table[a]});
    hi=std::min<u64>(hi,pool.size());
    for (u64 i=lo;i<hi;++i) {
        Entry c=pool.begin()[i];
        if (c.value>max_c) break;
        if (c.value<=out.floor || c.radical<min_c_rad) continue;
        U threshold=exact_threshold(c.value);
        for (Entry a:as) {
            ++out.considered;
            if (std::gcd(a.radical,c.radical)!=1) continue;
            u64 known=u64(a.radical)*c.radical;
            U b=c.value-a.value;
            U radical=bounded_factor(b,threshold/known,out.divisors);
            if (radical) out.exact(a.value,b,c.value,known*radical);
        }
    }
}

struct LiftRatio {
    U numerator,denominator,num_rad,den_rad;
    bool negative=false;

    double gap() const {
        return std::log1p((double)(numerator-denominator)/(double)denominator);
    }

    double priority() const {
        double size=std::log((double)numerator);
        double support=std::log((double)num_rad)+std::log((double)den_rad);
        return support+.3*size+.7*std::log(gap());
    }
};

void cap_ratios(std::vector<LiftRatio>& ratios,size_t cap) {
    std::sort(ratios.begin(),ratios.end(),[](const LiftRatio& a,const LiftRatio& b){
        if (a.numerator!=b.numerator) return a.numerator<b.numerator;
        if (a.denominator!=b.denominator) return a.denominator<b.denominator;
        return a.negative<b.negative;
    });
    ratios.erase(std::unique(ratios.begin(),ratios.end(),[](const LiftRatio& a,const LiftRatio& b){
        return a.numerator==b.numerator && a.denominator==b.denominator && a.negative==b.negative;
    }),ratios.end());
    if (ratios.size()<=cap) return;
    struct Ranked { double score; size_t index; };
    std::vector<Ranked> ranking;
    ranking.reserve(ratios.size());
    for (size_t i=0;i<ratios.size();++i) ranking.push_back({ratios[i].priority(),i});
    std::nth_element(ranking.begin(),ranking.begin()+cap,ranking.end(),
                     [](Ranked a,Ranked b){return a.score<b.score;});
    std::vector<LiftRatio> result;
    result.reserve(cap);
    for (size_t i=0;i<cap;++i) result.push_back(ratios[ranking[i].index]);
    ratios.swap(result);
}

void lift_fold(const std::string& file,u32 prime,unsigned exponent,unsigned stages,unsigned width,
               u32 beam,Reporter& out,bool signed_mode=false) {
    constexpr U maximum=U(1)<<124;
    u64 modulus=u64(capped_power(prime,exponent,UINT64_MAX));
    if (modulus<3) throw std::runtime_error("unsupported initial lift modulus");
    auto entries=load(file);
    std::vector<Residue> input;
    FastRemainder remainder(modulus);
    for (u32 i=0;i<entries.size();++i) {
        if (!(entries[i].radical%prime)) continue;
        u64 residue=remainder(entries[i].value);
        bool negative=signed_mode && residue>modulus/2;
        input.push_back({negative ? modulus-residue : residue,i,negative});
    }
    sort_residues(input,modulus);
    std::vector<LiftRatio> ratios;
    for (size_t i=1;i<input.size();++i) {
        const Entry high=entries[input[i].index];
        size_t first=i>width ? i-width : 0;
        for (size_t j=i;j>first && input[j-1].key==input[i].key;--j) {
            Entry low=entries[input[j-1].index];
            if (std::gcd(high.radical,low.radical)!=1) continue;
            ratios.push_back({high.value,low.value,high.radical,low.radical,input[i].negative!=input[j-1].negative});
        }
    }
    cap_ratios(ratios,beam);
    for (unsigned step=0;step<stages && !ratios.empty();++step) {
        u64 digits=step%2==0 && exponent>=2 ? u64(prime)*prime : prime;
        if (modulus>UINT64_MAX/digits) break;
        std::vector<FoldKey> keys;
        keys.reserve(ratios.size());
        for (u32 i=0;i<ratios.size();++i) {
            const auto& r=ratios[i];
            U difference=r.negative ? r.numerator+r.denominator : r.numerator-r.denominator;
            u64 inverse=invert(r.denominator%digits,digits);
            if (!inverse || difference%modulus) continue;
            out.known(r.numerator,r.denominator,r.num_rad,r.den_rad,r.negative,modulus,prime);
            u64 key=U((difference/modulus)%digits)*inverse%digits;
            if (r.negative && key) key=digits-key;
            keys.push_back({key,r.gap(),i,r.negative});
        }
        if (step+1==stages) break;
        std::sort(keys.begin(),keys.end(),[](const FoldKey& a,const FoldKey& b) {
            if (a.key!=b.key) return a.key<b.key;
            return a.log_gap<b.log_gap;
        });
        std::vector<LiftRatio> next;
        for (size_t i=1;i<keys.size();++i) {
            const auto& a=ratios[keys[i].index];
            size_t first=i>width ? i-width : 0;
            for (size_t j=i;j>first && keys[j-1].key==keys[i].key;--j) {
                const auto& b=ratios[keys[j-1].index];
                U gn=gcd(a.numerator,b.numerator),gd=gcd(a.denominator,b.denominator);
                U ax=a.numerator/gn,by=b.denominator/gd,bx=b.numerator/gn,ay=a.denominator/gd;
                if (ax>maximum/by || bx>maximum/ay) continue;
                U x=ax*by,y=bx*ay;
                if (x==y) continue;
                U r1=gcd(a.num_rad,ax),r2=gcd(b.den_rad,by);
                U s1=gcd(b.num_rad,bx),s2=gcd(a.den_rad,ay);
                r2/=gcd(r1,r2);
                s2/=gcd(s1,s2);
                if (r1>maximum/r2 || s1>maximum/s2) continue;
                U rx=r1*r2,ry=s1*s2;
                if (x<y) {
                    std::swap(x,y);
                    std::swap(rx,ry);
                }
                next.push_back({x,y,rx,ry,a.negative!=b.negative});
            }
        }
        cap_ratios(next,beam);
        ratios.swap(next);
        modulus*=digits;
    }
}

#include "cyclotomic.inc"

U homogeneous_cyclotomic(unsigned index,U n,U m) {
    const auto& coefficients=cyclotomic_coefficients[index];
    I value=coefficients.front();
    U power=1;
    for (size_t i=1;i<coefficients.size();++i) {
        power*=m;
        value=value*I(n)+I(power)*coefficients[i];
    }
    return magnitude(value);
}

void power_families(const std::string& file,u64 lo,u64 hi,unsigned exponent,unsigned max_small,
                    bool just_unit,Reporter& out) {
    if (exponent<2 || exponent>14 || !max_small) throw std::runtime_error("invalid factored power family");
    MappedEntries pool(file);
    hi=std::min<u64>(hi,pool.size());
    auto table=radical_table(max_small);
    std::vector<ForcedPrimePower> small;
    for (u32 n=1;n<=max_small;++n) {
        if (table[n]>97) continue;
        U power=capped_power(n,exponent,U(1)<<118);
        if (power) small.push_back({u64(n),table[n]});
    }
    for (u64 i=lo;i<hi;++i) {
        Entry side=pool.begin()[i];
        U right=capped_power(side.value,exponent,U(1)<<118);
        if (!right || right*2<=out.floor) continue;
        for (const auto& piece:small) {
            U m=piece.power;
            if (m>=side.value) break;
            if (just_unit && m>1) break;
            if (std::gcd(side.radical,piece.prime)!=1) continue;
            U left=capped_power(m,exponent,U(1)<<118);
            if (!left) continue;
            for (bool sum:{false,true}) {
                U c=sum ? left+right : right;
                if (c<=out.floor) continue;
                ++out.considered;
                U final_r=U(side.radical)*piece.prime;
                long double cutoff=std::pow((double)c,1/out.min_quality);
                for (unsigned d=sum ? 2*exponent : exponent;d>0;--d) {
                    if (sum ? (2*exponent%d!=0 || exponent%d==0) : (exponent%d!=0)) continue;
                    U v=homogeneous_cyclotomic(d,side.value,m);
                    if (!v) {
                        final_r=0;
                        break;
                    }
                    U part=upper_radical(v,out.divisors,cutoff/(long double)final_r);
                    part/=gcd(part,final_r);
                    if ((long double)part>cutoff/(long double)final_r) {
                        final_r=0;
                        break;
                    }
                    final_r*=part;
                }
                if (final_r) out.exact(left,sum ? right : right-left,c,final_r);
            }
        }
    }
}

struct PowerCoefficient {
    u32 value,radical;
};

std::vector<PowerCoefficient> coefficients_of_degree(unsigned degree,u32 cap) {
    auto ps=primes(cap);
    std::vector<PowerCoefficient> result;
    auto visit=[&](auto& self,u32 value,u32 radical,size_t from) -> void {
        result.push_back({value,radical});
        for (size_t i=from;i<ps.size() && ps[i]<=cap/radical;++i) {
            u32 p=ps[i];
            u64 next=value;
            for (unsigned exponent=1;exponent<degree;++exponent) {
                next*=p;
                if (next>UINT32_MAX) break;
                self(self,u32(next),radical*p,i+1);
            }
        }
    };
    visit(visit,1,1,0);
    std::sort(result.begin(),result.end(),[](PowerCoefficient a,PowerCoefficient b){
        return a.radical==b.radical ? a.value<b.value : a.radical<b.radical;
    });
    return result;
}

void structured_relation(PowerCoefficient a,PowerCoefficient b,unsigned n,bool sum,u64 modulus,u32 p,Basis v,
                         const std::vector<u32>& table,Reporter& out) {
    U x=magnitude(v.x),y=magnitude(v.y);
    if (!x || !y || (n%2 && ((v.x<0)!=(v.y<0))) || gcd(x,y)!=1 ||
        gcd(x,b.radical)!=1 || gcd(y,a.radical)!=1) return;
    U lhs=capped_power(x,n,(U(1)<<124)/a.value)*a.value;
    U rhs=capped_power(y,n,(U(1)<<124)/b.value)*b.value;
    if (!lhs || !rhs || lhs+rhs<=out.floor) return;
    U delta=sum ? lhs+rhs : lhs>rhs ? lhs-rhs : rhs-lhs;
    if (!delta || delta%modulus) return;
    U rx=combined_rad({a.value,a.radical},x,table,out);
    U ry=combined_rad({b.value,b.radical},y,table,out);
    out.known(lhs,rhs,rx,ry,sum,modulus,p);
}

void structured_padic(u32 first,u32 last,u32 cap,unsigned n,u32 p,unsigned width,u64 gl,u64 gh,
                      unsigned skew,Reporter& out) {
    auto coefficients=coefficients_of_degree(n,cap);
    auto table=radical_table(1000000);
    last=std::min<u32>(last,coefficients.size());
    for (u32 i=first;i<last;++i) {
        PowerCoefficient a=coefficients[i];
        if (a.value%p==0) continue;
        for (size_t j=i;j<coefficients.size();++j) {
            PowerCoefficient b=coefficients[j];
            if (u64(a.radical)*b.radical>cap*cap/2) break;
            if (b.value%p==0 || std::gcd(a.radical,b.radical)!=1) continue;
            long double scale=std::pow((long double)a.value/b.value,1.0L/n);
            for (bool sum:{false,true}) {
                auto roots=roots_mod_prime(a.value,b.value,n,sum,p);
                for (u64 modulus=p;modulus<=gh && !roots.empty();) {
                    if (modulus>=gl) {
                        for (u64 root:roots) {
                            I x=root;
                            if (root>modulus/2) x-=modulus;
                            auto [u,v]=reduce({I(modulus),0},{x,1},scale*skew,1,0);
                            structured_relation(a,b,n,sum,modulus,p,u,table,out);
                            for (I l=1;l<=width;++l)
                                for (I k=-I(width);k<=width;++k)
                                    if (gcd(magnitude(l),magnitude(k))==1)
                                        structured_relation(a,b,n,sum,modulus,p,{k*u.x+l*v.x,k*u.y+l*v.y},table,out);
                        }
                    }
                    if (modulus>gh/p) break;
                    roots=lift_roots(roots,a.value,b.value,n,sum,p,modulus);
                    modulus*=p;
                }
            }
        }
    }
}

void power_collision(const std::string& file,const std::string& radical_file,U coefficient,u32 coefficient_rad,
                     u64 modulus,u32 modulus_rad,unsigned degree,u32 roots_max,Reporter& out) {
    constexpr U cap=U(1)<<124;
    if (!coefficient || !coefficient_rad || !modulus_rad || modulus<3 || degree<2 ||
        std::gcd(coefficient_rad,modulus_rad)!=1) throw std::runtime_error("invalid power collision");
    MappedEntries known(file);
    MappedRadicals table(radical_file);
    roots_max=std::min<size_t>(roots_max,table.maximum());
    std::vector<Residue> roots;
    roots.reserve(roots_max);
    FastRemainder remainder(modulus);
    u64 stride=remainder(coefficient);
    for (u32 root=2;root<=roots_max;++root) {
        if (std::gcd(table[root],modulus_rad)!=1) continue;
        U power=capped_power(root,degree,cap/coefficient);
        if (!power) break;
        u64 rem=remainder(U(remainder(power))*stride);
        bool negative=rem>modulus/2;
        roots.push_back({negative ? modulus-rem : rem,root,negative});
    }
    sort_residues(roots,modulus);
    size_t mask=64;
    while (mask<roots.size()*16) mask*=2;
    std::vector<u64> filter(mask/64);
    --mask;
    for (const auto& r:roots) {
        size_t hash=mix(r.key)&mask;
        filter[hash/64]|=u64(1)<<(hash%64);
    }
    for (const Entry& b:known) {
        if (std::gcd(b.radical,coefficient_rad)!=1) continue;
        u64 rem=remainder(b.value);
        bool negative=rem>modulus/2;
        u64 key=negative ? modulus-rem : rem;
        u64 h=mix(key)&mask;
        if (!(filter[h/64]>>(h%64)&1)) continue;
        auto first=std::lower_bound(roots.begin(),roots.end(),key,
                                    [](const Residue& r,u64 value){return r.key<value;});
        for (;first!=roots.end() && first->key==key;++first) {
            u64 rad=std::lcm<u64>(coefficient_rad,table[first->index]);
            U value=capped_power(first->index,degree,cap/coefficient)*coefficient;
            out.known(value,b.value,rad,b.radical,negative!=first->negative,modulus,modulus_rad);
        }
    }
}

void powered_pool(const std::string& output,U minimum,U maximum,u32 max_base,u32 max_rad,unsigned exponent_min,
                  unsigned exponent_max,u32 coefficient) {
    auto table=radical_table(max_base);
    std::vector<Entry> values;
    for (unsigned exponent=exponent_min;exponent<=exponent_max;++exponent) {
        U low=root_floor((minimum+coefficient-1)/coefficient,exponent);
        U high=root_floor(maximum/coefficient,exponent);
        high=std::min<U>(high,max_base);
        for (u64 n=std::max<U>(2,low);n<=high;++n) {
            u64 rad=std::lcm<u64>(table[n],coefficient);
            if (rad>max_rad) continue;
            U value=capped_power(n,exponent,maximum/coefficient)*coefficient;
            if (minimum<=value) values.push_back({value,u32(rad)});
        }
    }
    std::sort(values.begin(),values.end(),[](const Entry& a,const Entry& b){return a.value<b.value;});
    values.erase(std::unique(values.begin(),values.end(),[](const Entry& a,const Entry& b){
        return a.value==b.value;
    }),values.end());
    std::ofstream out(output,std::ios::binary);
    out.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(Entry));
    if (!out) throw std::runtime_error("cannot write powered pool");
    std::cerr << "power pool " << output << " entries " << values.size() << "\n";
}

std::vector<u32> support_if_squarefree(u32 radical,const std::vector<u32>& primes_to_root) {
    std::vector<u32> factors;
    for (u32 p:primes_to_root) {
        if (u64(p)*p>radical) break;
        if (radical%p) continue;
        radical/=p;
        if (radical%p==0) return {};
        factors.push_back(p);
    }
    if (radical>1) factors.push_back(radical);
    return factors;
}

template<class Callback>
void all_powers(const std::vector<u32>& factors,size_t index,U value,U maximum,Callback& callback) {
    if (index==factors.size()) {
        callback(value);
        return;
    }
    u32 p=factors[index];
    U stop=maximum/p;
    while (true) {
        all_powers(factors,index+1,value,maximum,callback);
        if (value>stop) break;
        value*=p;
    }
}

template<class Callback>
bool sieve_small_radical(const std::vector<U>& xs,const std::vector<U>& ys,U maximum,U floor,
                         u64 known,u32 radical_limit,Callback&& visit) {
    if (!radical_limit || radical_limit>4096 || ys.size()>UINT32_MAX) return false;
    u64 small=1;
    unsigned exponent=1;
    while (exponent<16 && U(small)*radical_limit<=floor/512 &&
           U(small)*radical_limit*radical_limit<=UINT64_MAX) {
        small*=radical_limit;
        ++exponent;
    }
    if (exponent<3) return false;
    std::vector<u64> moduli;
    for (u32 prime:primes(radical_limit)) {
        if (known%prime==0) continue;
        U power=capped_power(prime,exponent,maximum);
        if (power) moduli.push_back(u64(power));
    }
    if (std::min(xs.size(),ys.size())<8*moduli.size()+16) return false;

    // A value with radical at most R and all exponents below e is at most R^(e-1).
    // Larger values must be divisible by one of the prime powers above.
    auto first=xs.begin();
    for (U y:ys) {
        U lower=y>small ? y-small : 1;
        while (first!=xs.end() && *first<lower) ++first;
        for (auto pos=first;pos!=xs.end() && *pos<=y+small;++pos) visit(*pos,y,false);
    }
    std::vector<Residue> residues;
    residues.reserve(ys.size());
    for (u64 modulus:moduli) {
        FastRemainder remainder(modulus);
        residues.clear();
        for (u32 i=0;i<ys.size();++i) {
            u64 r=remainder(ys[i]);
            bool negative=r>modulus/2;
            residues.push_back({negative ? modulus-r : r,i,negative});
        }
        sort_residues(residues,modulus);
        for (U x:xs) {
            u64 r=remainder(x);
            bool negative=r>modulus/2;
            u64 key=negative ? modulus-r : r;
            auto pos=std::lower_bound(residues.begin(),residues.end(),key,
                [](const Residue& row,u64 value){return row.key<value;});
            for (;pos!=residues.end() && pos->key==key;++pos) {
                U y=ys[pos->index];
                bool sum=negative!=pos->negative;
                U z=sum ? x+y : x>y ? x-y : y-x;
                if (z>small) visit(x,y,sum);
            }
        }
    }
    return true;
}

void exact_rectangle(U maximum,u32 rx,u32 range_begin,u64 range_end,Reporter& out,bool two_smallest=true) {
    if (out.floor>=maximum || !rx || !range_begin || range_begin<rx || range_end>u64(UINT32_MAX)+1)
        throw std::runtime_error("invalid exact rectangle");
    if (range_end<=range_begin) return;
    U threshold=exact_threshold(maximum);
    if (U(rx)*range_begin*(two_smallest ? range_begin : 1)>threshold) return;
    U max_rest=threshold/(u64(rx)*range_begin);
    U cutoff=root_floor(max_rest,2)+512;
    if (cutoff>UINT32_MAX/2) throw std::runtime_error("prime table exceeds 32 bit range");
    auto divisors=divs(u32(cutoff));
    while (U(divisors.back().value)*divisors.back().value<=max_rest) {
        cutoff*=2;
        if (cutoff>UINT32_MAX/2) throw std::runtime_error("prime table exceeds 32 bit range");
        divisors=divs(u32(cutoff));
    }
    auto sieve=primes(u32(root_floor(range_end,2))+1);
    auto xprimes=support_if_squarefree(rx,sieve);
    if (rx!=1 && xprimes.empty()) return;
    std::vector<U> xs;
    auto append=[&](U x){xs.push_back(x);};
    all_powers(xprimes,0,rx,maximum,append);
    std::sort(xs.begin(),xs.end());
    for (u64 next=range_begin;next<range_end;++next) {
        u32 ry=next;
        if (U(rx)*ry*(two_smallest ? ry : 1)>threshold) break;
        if (std::gcd(rx,ry)!=1) continue;
        auto yprimes=support_if_squarefree(ry,sieve);
        if (ry!=1 && yprimes.empty()) continue;
        U known=U(rx)*ry;
        U broad=threshold/known;
        auto inspect=[&](U x,U y,bool sum) {
            U large=std::max(x,y),small=std::min(x,y);
            U c=sum ? x+y : large;
            U z=sum ? c : large-small;
            if (!z || c<=out.floor || c>maximum) return;
            ++out.considered;
            U r=bounded_factor(z,broad,divisors);
            if (!r) return;
            U tight=exact_threshold(c)/known;
            if (r>tight) r=bounded_factor(z,tight,divisors);
            if (r) out.exact(sum ? small : z,sum ? large : small,c,r*known);
        };
        auto compare=[&](U y) {
            auto starting=y>out.floor ? xs.begin() : std::upper_bound(xs.begin(),xs.end(),out.floor-y);
            for (auto position=starting;position!=xs.end();++position) {
                inspect(*position,y,false);
                inspect(*position,y,true);
            }
        };
        if (!two_smallest && broad<=4096) {
            std::vector<U> ys;
            auto append_y=[&](U y){ys.push_back(y);};
            all_powers(yprimes,0,ry,maximum,append_y);
            std::sort(ys.begin(),ys.end());
            if (!sieve_small_radical(xs,ys,maximum,out.floor,u64(known),u32(broad),inspect))
                for (U y:ys) compare(y);
        } else {
            all_powers(yprimes,0,ry,maximum,compare);
        }
    }
}

struct UnitValue { U value,radical; };

std::vector<UnitValue> units_in(const std::vector<u32>& support,u32 mask,U maximum,bool exact_mask=false) {
    std::vector<UnitValue> values;
    auto visit=[&](auto& self,U value,U radical,unsigned i) -> void {
        if (i==support.size()) {
            values.push_back({value,radical});
            return;
        }
        self(self,value,radical,i+1);
        if (!(mask>>i&1)) return;
        u32 p=support[i];
        U stop=maximum/p;
        while (value<=stop) {
            value*=p;
            self(self,value,radical*p,i+1);
        }
    };
    U current=1;
    if (exact_mask) {
        for (size_t i=0;i<support.size();++i) {
            if (!(mask>>i&1)) continue;
            if (current>maximum/support[i]) return values;
            current*=support[i];
        }
        // The fixed radical is restored after enumerating the extra powers.
        visit(visit,current,1,0);
        for (auto& entry:values) entry.radical=current;
    } else {
        visit(visit,1,1,0);
    }
    std::sort(values.begin(),values.end(),[](UnitValue a,UnitValue b){return a.value<b.value;});
    return values;
}

U support_radical(U n,const std::vector<Divisor>& allowed,bool exact_mask=false) {
    U radical=1;
    U count=0;
    for (const Divisor& d:allowed) {
        if (!d.divides(n)) {
            if (exact_mask) return 0;
            continue;
        }
        ++count;
        radical*=d.value;
        do n=d.quotient(n); while (d.divides(n));
        if (n==1) return exact_mask && count!=allowed.size() ? 0 : radical;
    }
    return n==1 ? radical : 0;
}

void fixed_support(U maximum,u64 first,u64 end,const std::vector<u32>& support,Reporter& out,bool exact_mask=false) {
    if (support.size()>17 || support.empty() || maximum<=out.floor || maximum>~U(0)/2)
        throw std::runtime_error("unsupported fixed prime support");
    if (std::find(support.begin(),support.end(),2)==support.end()) return;
    if (exact_mask) {
        U cap=exact_radical_limit(maximum),radical=1;
        for (u32 p:support) {
            if (radical>cap/p) return;
            radical*=p;
        }
    }
    long double scale=std::log((long double)maximum);
    std::vector<long double> weights;
    for (u32 p:support) weights.push_back(std::log(scale/std::log((long double)p)+.5L));
    std::array<long double,18> log_factorial{};
    for (unsigned i=0;i<=support.size();++i) log_factorial[i]=std::lgamma((long double)i+1);
    std::unordered_map<u32,std::vector<UnitValue>> cache;
    std::unordered_map<u32,std::vector<Divisor>> allowed;
    for (u64 number=first;number<end;++number) {
        if (number%3) continue;
        u64 rest=number;
        std::array<u32,3> groups{};
        bool seen_second=false,valid=true;
        for (unsigned i=0;i<support.size();++i) {
            unsigned side=rest%3;
            rest/=3;
            if (side==1) seen_second=true;
            if (side==2 && !seen_second) {
                valid=false;
                break;
            }
            groups[side]|=u32(1)<<i;
        }
        if (!valid || rest) continue;
        auto ranking=[&](u32 m) {
            long double score=0;
            unsigned count=0;
            for (unsigned i=0;i<support.size();++i) {
                if (!(m>>i&1)) continue;
                score+=weights[i];
                ++count;
            }
            return score-log_factorial[count];
        };
        std::sort(groups.begin(),groups.end(),[&](u32 a,u32 b){return ranking(a)<ranking(b);});
        auto load_units=[&](u32 mask)->const std::vector<UnitValue>& {
            auto [it,created]=cache.try_emplace(mask);
            if (created) it->second=units_in(support,mask,maximum,exact_mask);
            return it->second;
        };
        auto [it,created]=allowed.try_emplace(groups[2]);
        if (created) {
            for (unsigned i=0;i<support.size();++i) if (groups[2]>>i&1) {
                u32 p=support[i];
                U inv=p;
                for (unsigned j=0;j<7;++j) inv*=2-p*inv;
                it->second.push_back({inv,~U(0)/p,p});
            }
        }
        const auto& xs=load_units(groups[0]);
        const auto& ys=load_units(groups[1]);
        auto upper_y=[&](U value) {
            return std::upper_bound(ys.begin(),ys.end(),value,[](U n,UnitValue v){return n<v.value;});
        };
        auto inspect=[&](UnitValue x,UnitValue y,bool sum,bool count) {
            U large=std::max(x.value,y.value),small=std::min(x.value,y.value);
            U c=sum ? large+small : large;
            U difference=sum ? c : large-small;
            if (c<=out.floor || c>maximum || !difference) return;
            if (count) ++out.considered;
            U r=support_radical(difference,it->second,exact_mask);
            if (!r) return;
            U cap=exact_radical_limit(c)/r;
            if (x.radical<=cap/y.radical)
                out.exact(sum ? small : difference,sum ? large : small,c,r*x.radical*y.radical);
        };
        u64 modulus=1;
        if (exact_mask) for (const auto& divisor:it->second) {
            if (modulus>UINT64_MAX/divisor.value) break;
            modulus*=divisor.value;
        }
        if (modulus>=8 && std::min(xs.size(),ys.size())>=64 && ys.size()<=UINT32_MAX) {
            FastRemainder remainder(modulus);
            std::vector<Residue> residues;
            residues.reserve(ys.size());
            for (u32 i=0;i<ys.size();++i) {
                u64 r=remainder(ys[i].value);
                bool negative=r>modulus/2;
                residues.push_back({negative ? modulus-r : r,i,negative});
            }
            sort_residues(residues,modulus);
            auto above_floor=upper_y(out.floor);
            for (UnitValue x:xs) {
                // Count the in-range pairs as before, including those rejected in bulk.
                auto first_sum=x.value>out.floor ? ys.begin() : upper_y(out.floor-x.value);
                out.considered+=upper_y(maximum-x.value)-first_sum;
                out.considered+=x.value>out.floor ? ys.size()-(x.value==1 && ys.front().value==1)
                                                  : ys.end()-above_floor;
                u64 r=remainder(x.value);
                bool negative=r>modulus/2;
                u64 key=negative ? modulus-r : r;
                auto first_match=std::lower_bound(residues.begin(),residues.end(),key,
                    [](const Residue& row,u64 value){return row.key<value;});
                for (auto match=first_match;match!=residues.end() && match->key==key;++match) {
                    bool sum=negative!=match->negative;
                    inspect(x,ys[match->index],sum,false);
                    if (!key || key==modulus-key) inspect(x,ys[match->index],!sum,false);
                }
            }
            continue;
        }
        for (UnitValue x:xs) {
            auto yfirst=x.value>out.floor ? ys.begin() : upper_y(out.floor-x.value);
            for (auto pos=yfirst;pos!=ys.end();++pos) {
                inspect(x,*pos,false,true);
                inspect(x,*pos,true,true);
            }
        }
    }
}

U maximal_power_base(U n) {
    const mp_limb_t limbs[]={mp_limb_t(n),mp_limb_t(n>>64)};
    __mpz_struct number;
    if (!mpz_perfect_power_p(mpz_roinit_n(&number,limbs,limbs[1]?2:1))) return n;
    for (unsigned power:std::array<unsigned,31>{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,
                                               59,61,67,71,73,79,83,89,97,101,103,107,109,113,127}) {
        if ((n>>(power-1))<=1) break;
        U root=root_floor(n,power);
        if (capped_power(root,power,n)==n) return maximal_power_base(root);
    }
    return n;
}

void extra_prime(U maximum,u32 first,u32 end,unsigned max_count,const std::vector<u32>& small_units,Reporter& out) {
    if (small_units.empty() || small_units.size()>16 || maximum<=out.floor)
        throw std::runtime_error("unsupported extra-prime fixed support");
    const u32 masks=1u<<small_units.size();
    auto known_divisors=divs(53);
    U global=exact_threshold(maximum);
    std::unordered_map<u32,std::vector<UnitValue>> cache;
    auto group=[&](u32 mask)->const std::vector<UnitValue>& {
        auto [it,created]=cache.try_emplace(mask);
        if (created) it->second=units_in(small_units,mask,maximum,true);
        return it->second;
    };
    for (u32 mask=first;mask<end && mask<masks;++mask) {
        if (std::popcount(mask)>int(max_count)) continue;
        const auto& xs=group(mask);
        u32 available=(masks-1)^mask;
        for (u32 subset=available;;subset=(subset-1)&available) {
            if (subset<mask) break;
            if (std::popcount(subset)<=int(max_count)) {
                const auto& ys=group(subset);
                for (UnitValue x:xs) {
                    auto it=x.value>out.floor ? ys.begin() : std::upper_bound(ys.begin(),ys.end(),out.floor-x.value,
                                              [](U n,UnitValue v){return n<v.value;});
                    for (;it!=ys.end();++it) {
                        UnitValue y=*it;
                        U radical=x.radical*y.radical;
                        U cap=global/radical;
                        if (cap<59) continue;
                        U major=std::max(x.value,y.value),minor=std::min(x.value,y.value);
                        for (bool sum:{false,true}) {
                            U c=sum ? major+minor : major;
                            U z=sum ? c : major-minor;
                            if (c<=out.floor || c>maximum || !z) continue;
                            ++out.considered;
                            U rem=z,r=1;
                            for (const auto& d:known_divisors) {
                                if (!d.divides(rem)) continue;
                                r*=d.value;
                                do rem=d.quotient(rem); while (d.divides(rem));
                                if (r*59>cap || rem==1) break;
                            }
                            if (rem==1 || r*59>cap) continue;
                            U p=maximal_power_base(rem);
                            if (p>cap/r || p<59 || !miller_rabin_64(u64(p))) continue;
                            U product=radical*r*p;
                            if (product<=exact_threshold(c))
                                out.exact(sum ? minor : z,sum ? major : minor,c,product);
                        }
                    }
                }
            }
            if (!subset) break;
        }
    }
}
