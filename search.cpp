#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <array>
#include <bit>
#include <unordered_map>
#include <gmp.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

using U = __uint128_t;
using I = __int128_t;
using u64 = uint64_t;
using u32 = uint32_t;

U number(const std::string& str) {
    U result = 0;
    for (char c : str) {
        if (c < '0' || c > '9' || result > (~U(0) - (c - '0')) / 10)
            throw std::runtime_error("invalid unsigned 128-bit number: " + str);
        result = 10 * result + c - '0';
    }
    return result;
}

std::string decimal(U n) {
    std::string result;
    do {
        result += char('0' + n % 10);
        n /= 10;
    } while (n);
    std::reverse(result.begin(), result.end());
    return result;
}

U gcd(U a, U b) {
    while (b > UINT64_MAX) {
        U rest=a%b;
        a=b;
        b=rest;
    }
    if (!b) return a;
    return std::gcd(u64(a<=UINT64_MAX ? a : a%b),u64(b));
}

struct FastRemainder {
    u64 modulus, reciprocal, radix;
    explicit FastRemainder(u64 mod)
        : modulus(mod),reciprocal(u64((U(1)<<64)/mod)),radix(u64((U(1)<<64)%mod)) {}

    u64 part(u64 n) const {
        u64 q=U(n)*reciprocal>>64;
        u64 r=n-q*modulus;
        return r>=modulus ? r-modulus : r;
    }

    u64 operator()(U n) const {
        if (n<=UINT64_MAX) return part(u64(n));
        u64 high=part(u64(n>>64));
        if (modulus<=UINT32_MAX) return part(high*radix+part(u64(n)));
#ifdef __x86_64__
        u64 low=u64(n),quotient,remainder;
        // The high word is smaller than the divisor, so divq cannot
        // overflow its quotient register.
        asm("divq %4" : "=a"(quotient),"=d"(remainder)
                       : "a"(low),"d"(high),"r"(modulus));
        return remainder;
#else
        return n%modulus;
#endif
    }
};

std::vector<u32> primes(u32 limit) {
    std::vector<bool> composite(limit + 1);
    std::vector<u32> result;
    for (u32 p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        result.push_back(p);
        if (u64(p) * p <= limit) {
            for (u32 multiple = p * p; multiple <= limit; multiple += p) composite[multiple] = true;
        }
    }
    return result;
}

struct __attribute__((packed)) Entry {
    U value;
    u32 radical;
};

struct Pool {
    U minimum;
    U maximum;
    u32 cap;
    bool squareful;
    std::vector<u32> ps;
    std::vector<Entry> entries;

    void visit(U value, u32 radical, size_t next) {
        if (value >= minimum) entries.push_back({value,radical});
        u32 allowance = cap / radical;
        for (size_t i = next; i < ps.size() && ps[i] <= allowance; ++i) {
            u32 p = ps[i];
            U bound = maximum / p;
            u64 first_power=u64(p)*(squareful ? p : 1);
            if (value > (squareful ? maximum/first_power : bound)) break;
            U product = value * first_power;
            do {
                visit(product, radical * p, i + 1);
                if (product > bound) break;
                product *= p;
            } while (true);
        }
    }
};

void write_pool(const std::string& file, U lo, U hi, u32 cap, u32 prime_cap,bool squareful=false) {
    Pool pool{lo,hi,cap,squareful,primes(std::min(cap, prime_cap)),{}};
    pool.visit(1, 1, 0);
    std::sort(pool.entries.begin(), pool.entries.end(), [](Entry a, Entry b) {return a.value < b.value;});
    std::ofstream out(file, std::ios::binary);
    for (Entry entry : pool.entries) {
        out.write(reinterpret_cast<const char*>(&entry.value), sizeof(entry.value));
        out.write(reinterpret_cast<const char*>(&entry.radical), sizeof(entry.radical));
    }
    if (!out) throw std::runtime_error("cannot write pool");
    std::cerr << "pool " << file << " entries " << pool.entries.size() << "\n";
}

std::vector<Entry> load(const std::string& file, u64 begin=0, u64 end=UINT64_MAX) {
    std::ifstream in(file, std::ios::binary | std::ios::ate);
    auto bytes = in.tellg();
    if (bytes < 0 || bytes % 20) throw std::runtime_error("invalid pool: " + file);
    u64 count = bytes / sizeof(Entry);
    end = std::min(end, count);
    begin = std::min(begin, end);
    std::vector<Entry> result(end - begin);
    in.seekg(begin * sizeof(Entry));
    if (!in.read(reinterpret_cast<char*>(result.data()), result.size() * sizeof(Entry)))
        throw std::runtime_error("cannot read pool");
    return result;
}

struct Divisor {
    U inverse;
    U max;
    u32 value;
    bool divides(U n) const { return value == 2 ? !(n & 1) : n * inverse <= max; }
    U quotient(U n) const { return value==2 ? n>>1 : n*inverse; }
};

std::vector<Divisor> divs(u32 cap) {
    std::vector<Divisor> result;
    for (u32 p : primes(cap)) {
        U inv = p;
        for (int i = 0; i < 7; ++i) inv *= 2 - p * inv;
        result.push_back({inv, ~U(0) / p, p});
    }
    return result;
}

U root_floor(U n, unsigned exp) {
    long double val = (long double)n;
    long double rough = exp == 2 ? std::sqrt(val) : std::pow(val, 1.0L / exp);
    U estimate = U(rough);
    auto compare = [n,exp](U root) {
        if (!root) return -1;
        U power = 1;
        for (unsigned i = 0; i < exp; ++i) {
            if (power > n / root) return 1;
            power *= root;
        }
        return power < n ? -1 : 0;
    };
    int comparison = compare(estimate);
    while (comparison > 0) comparison = compare(--estimate);
    if (comparison == 0) return estimate;
    while (compare(estimate + 1) <= 0) ++estimate;
    return estimate;
}

// Returns an upper bound. For unresolved composites their full value suffices.
U upper_radical(U n, const std::vector<Divisor>& divisors, long double target) {
    U radical = 1;
    for (const auto& d : divisors) {
        if (!d.divides(n)) continue;
        radical *= d.value;
        do n=d.quotient(n); while (d.divides(n));
        if (n==1 || (long double)radical>target) break;
    }
    if ((long double)radical * (long double)n <= target || (long double)radical > target) return radical * n;
    static constexpr unsigned exponents[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127};
    constexpr uint64_t square_residues = 0x0202021202030213ULL;
    const mp_limb_t limbs[] = {mp_limb_t(n), mp_limb_t(n>>64)};
    __mpz_struct operand;
    if (!mpz_perfect_power_p(mpz_roinit_n(&operand,limbs,limbs[1] ? 2 : 1))) return radical*n;
    for (unsigned exp : exponents) {
        if ((n >> (exp - 1)) <= 1) break;
        if (exp == 2 && !(square_residues >> (uint64_t(n) & 63) & 1)) continue;
        U base = root_floor(n, exp);
        U power = 1;
        for (unsigned i = 0; i < exp; ++i) power *= base;
        if (power == n) return radical * upper_radical(base, divisors, target/(long double)radical);
    }
    return radical * n;
}

u64 factored_radical(u64 value,const std::vector<Divisor>& divisors);

struct Reporter {
    std::vector<Divisor> divisors;
    U floor;
    double min_quality;
    std::string method;
    u64 considered = 0;
    u64 reports = 0;
    bool factor_remaining = false;

    void known(U x, U y, U rx, U ry, bool sum, U presieved = 1, U presieved_rad = 1) {
        ++considered;
        if (x < y) std::swap(x,y);
        U z = sum ? x+y : x-y;
        U c = sum ? z : x;
        if (!z || !y || c <= floor || gcd(rx,ry) != 1) return;
        long double allowance = std::pow((double)c,1/min_quality) / ((double)rx*(double)ry);
        if (allowance < (long double)presieved_rad) return;
        U rest = z / presieved;
        if (presieved_rad>1) {
            U shared;
            while ((shared=gcd(rest,presieved_rad))>1) rest/=shared;
        }
        U r = upper_radical(rest,divisors,allowance / (long double)presieved_rad)*presieved_rad;
        if ((long double)r > allowance && factor_remaining && rest<=UINT64_MAX &&
            (long double)r<=allowance*1.0e11L)
            r=U(factored_radical(u64(rest),divisors))*presieved_rad;
        if ((long double)r > allowance) return;
        U rad = r * rx * ry;
        double quality = std::log((long double)c) / std::log((long double)rad);
        U a = sum ? y : std::min(y,z);
        U b = sum ? x : std::max(y,z);
        std::cout << decimal(a) << ' ' << decimal(b) << ' ' << decimal(c) << ' '
                  << decimal(rad) << ' ' << std::setprecision(12) << quality << ' ' << method << std::endl;
        ++reports;
    }

    void check(Entry x, Entry y, bool sum, U presieved = 1, U presieved_rad = 1) {
        known(x.value,y.value,x.radical,y.radical,sum,presieved,presieved_rad);
    }

    void exact(U a, U b, U c, U rad) {
        if (c <= floor || !a || !b || a+b != c || rad<2 || gcd(a,b) != 1) return;
        double quality = std::log((long double)c) / std::log((long double)rad);
        if (quality < min_quality) return;
        if (a>b) std::swap(a,b);
        std::cout << decimal(a) << ' ' << decimal(b) << ' ' << decimal(c) << ' '
                  << decimal(rad) << ' ' << std::setprecision(12) << quality << ' ' << method << std::endl;
        ++reports;
    }
};

void nearby(const std::vector<Entry>& pool, u64 lo, u64 hi, unsigned neighbors, Reporter& out) {
    hi = std::min<u64>(hi, pool.size());
    for (u64 i = lo; i < hi; ++i) {
        u64 first = i > neighbors ? i - neighbors : 0;
        for (u64 j = first; j < i; ++j) out.check(pool[i],pool[j],false);
    }
}

std::vector<Entry> smallest_radicals(const std::vector<Entry>& pool, u32 cap) {
    std::vector<Entry> result;
    for (Entry e : pool) if (e.radical <= cap) result.push_back(e);
    return result;
}

void pairs(const std::vector<Entry>& pool, u64 lo, u64 hi, u32 first_cap, u32 second_cap,
           Reporter& out) {
    auto rows = smallest_radicals(pool, first_cap);
    auto columns = smallest_radicals(pool, second_cap);
    hi = std::min<u64>(hi, rows.size());
    for (u64 i = lo; i < hi; ++i) {
        for (Entry e : columns) {
            if (e.radical <= first_cap && e.value >= rows[i].value) continue;
            out.check(rows[i],e,false);
            out.check(rows[i],e,true);
        }
    }
}

struct Residue { u64 key; u32 index; bool negative; };

void sort_residues(std::vector<Residue>& values,u64 modulus) {
    constexpr unsigned bits=11;
    constexpr unsigned buckets=1<<bits;
    constexpr unsigned mask=buckets-1;
    std::vector<Residue> sorted(values.size());
    for (unsigned shift=0; (modulus>>shift)>0; shift+=bits) {
        std::array<u32,buckets> counts{};
        for (const auto& value:values) ++counts[(value.key>>shift)&mask];
        u32 index=0;
        for (u32& count:counts) {
            u32 end=index+count;
            count=index;
            index=end;
        }
        for (const auto& value:values) sorted[counts[(value.key>>shift)&mask]++]=value;
        values.swap(sorted);
        if (shift+bits>=64) break;
    }
}

void collide(const std::vector<Entry>& pool, u64 modulus, u64 rad, Reporter& out, u32 window=0) {
    if (modulus < 3 || pool.size()>UINT32_MAX) throw std::runtime_error("unsupported modulus or pool size");
    std::vector<Residue> values;
    values.reserve(pool.size());
    FastRemainder remainder(modulus);
    for (u32 i = 0; i < pool.size(); ++i) {
        if (std::gcd<u64>(pool[i].radical,rad) != 1) continue;
        const u64 rem = remainder(pool[i].value);
        const bool negative = rem > modulus/2;
        values.push_back({negative ? modulus-rem : rem, i, negative});
    }
    sort_residues(values,modulus);
    for (size_t i = 1; i < values.size(); ++i) {
        size_t stop=window && i>window ? i-window : 0;
        for (size_t j = i; j > stop && values[i].key == values[j-1].key; --j) {
            const auto& a = values[i];
            const auto& b = values[j-1];
            out.check(pool[a.index],pool[b.index],a.negative!=b.negative,modulus,rad);
        }
    }
}

#include "methods.inc"

int main(int argc, char** argv) {
    try {
        if (argc < 2) throw std::runtime_error("missing mode");
        const std::string mode = argv[1];
        if ((mode == "gen" || mode == "gen-squareful") && argc == 7) {
            write_pool(argv[2],number(argv[3]),number(argv[4]),std::stoul(argv[5]),std::stoul(argv[6]),
                       mode == "gen-squareful");
            return 0;
        }
        if (mode == "ratios" && argc == 6) {
            write_ratios(argv[2],argv[3],std::stoul(argv[4]),std::stoull(argv[5]));
            return 0;
        }
        if (mode == "catratios" && argc == 8) {
            catalog_ratios(argv[2],argv[3],std::stoull(argv[4]),std::stoull(argv[5]),
                           std::stoull(argv[6]),std::stoul(argv[7]));
            return 0;
        }
        if (mode == "radtable" && argc == 4) {
            write_radicals(argv[2],std::stoul(argv[3]));
            return 0;
        }
        if (mode=="powerpool" && argc==10) {
            powered_pool(argv[2],number(argv[3]),number(argv[4]),std::stoul(argv[5]),std::stoul(argv[6]),
                         std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]));
            return 0;
        }
        if (argc < 8) throw std::runtime_error("missing search arguments");
        auto start = std::chrono::steady_clock::now();
        Reporter out{divs(std::stoul(argv[5])),number(argv[3]),std::stod(argv[4]),mode};
        out.factor_remaining=mode.ends_with("-factor");
        if (mode == "near" && argc == 9) {
            u64 lo = std::stoull(argv[6]);
            u64 hi = std::stoull(argv[7]);
            unsigned window = std::stoul(argv[8]);
            u64 overlap = std::min<u64>(lo,window);
            auto pool = load(argv[2],lo-overlap,hi);
            nearby(pool,overlap,pool.size(),window,out);
        } else if (mode == "pair" && argc == 10)
            pairs(load(argv[2]),std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),out);
        else if ((mode == "mod" || mode == "dual" || mode == "dual-factor") && (argc == 8 || argc == 9))
            collide(load(argv[2]),std::stoull(argv[6]),std::stoull(argv[7]),out,argc==9 ? std::stoul(argv[8]) : 0);
        else if (mode == "cf" && argc == 9)
            cf_pairs(load(argv[2]),std::stoull(argv[6]),std::stoull(argv[7]),std::stoull(argv[8]),out);
        else if ((mode=="power-cf" || mode=="power-cf-factor") && argc==10)
            power_convergents(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),number(argv[9]),out);
        else if ((mode=="padic-cf" || mode=="padic-cf-factor") && argc==14)
            power_convergents(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),number(argv[9]),out,
                std::stoul(argv[10]),std::stoul(argv[11]),std::stoul(argv[12]),std::stoull(argv[13]));
        else if ((mode=="padic-cf-cell" || mode=="padic-cf-cell-factor") && argc==16) {
            u32 p=std::stoul(argv[10]),q=std::stoul(argv[13]);
            u64 second=fraction_second_modulus(p,q,std::stoul(argv[14]));
            u64 density=std::stoull(argv[15]);
            if (p<2 || !density) throw std::runtime_error("invalid powered continued-fraction cell");
            PoweredFractions fractions(std::stoul(argv[11]),number(argv[12]),out);
            fractions.search({number(argv[6]),u32(std::stoul(argv[7]))},{number(argv[8]),u32(std::stoul(argv[9]))},
                             p,q,second,density);
        }
        else if (mode == "lat" && argc == 10)
            lattice(load(argv[2]),std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),out);
        else if (mode == "sunit" && argc == 9)
            sunit(load(argv[2]),std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if ((mode == "padic" && argc == 14) || (mode == "padic-skew" && argc == 15))
            lifted(std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                   std::stoul(argv[10]),std::stoul(argv[11]),std::stoull(argv[12]),std::stoull(argv[13]),
                   argc==15 ? std::stold(argv[14]) : 1,out);
        else if ((mode == "padic-box" && argc == 13) || (mode == "padic-box-crt" && argc == 15))
            lifted_box(std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                       std::stoul(argv[10]),number(argv[11]),std::stoul(argv[12]),out,
                       argc==15 ? std::stoul(argv[13]) : 0,argc==15 ? std::stoul(argv[14]) : 0);
        else if ((mode=="padic-diagonal" || mode=="padic-diagonal-factor") && argc==16)
            lifted_box(std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                       std::stoul(argv[10]),number(argv[11]),std::stoul(argv[12]),out,
                       std::stoul(argv[13]),std::stoul(argv[14]),std::stoull(argv[15]));
        else if ((mode=="padic-coeff" && argc==14) ||
                 ((mode=="padic-diagonal-sweep" || mode=="padic-diagonal-sweep-factor") && argc==15))
            lifted_coefficient_sweep(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),
                std::stoul(argv[9]),number(argv[10]),std::stoul(argv[11]),std::stoul(argv[12]),std::stoul(argv[13]),out,
                argc==15 ? std::stoull(argv[14]) : 0);
        else if ((mode=="padic-coeff-cell" && argc==16) || (mode=="padic-diagonal-cell" && argc==17)) {
            PadicBox box(std::stoul(argv[10]),std::stoul(argv[14]),std::stoul(argv[11]),
                number(argv[12]),std::stoul(argv[13]),std::stoul(argv[15]),out,1000000,
                argc==17 ? std::stoull(argv[16]) : 0);
            box.search({number(argv[6]),u32(std::stoul(argv[7]))},{number(argv[8]),u32(std::stoul(argv[9]))});
        }
        else if ((mode=="mixed-padic" || mode=="mixed-padic-factor") && argc==19)
            mixed_power_crt({number(argv[6]),u32(std::stoul(argv[7]))},{number(argv[8]),u32(std::stoul(argv[9]))},
                std::stoul(argv[10]),std::stoul(argv[11]),std::stoul(argv[12]),std::stoul(argv[13]),
                std::stoul(argv[14]),std::stoul(argv[15]),std::stoull(argv[16]),std::stoull(argv[17]),number(argv[18]),out);
        else if ((mode=="wide-padic" || mode=="wide-padic-factor") && argc==13)
            wide_power_sweep(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),number(argv[9]),
                             std::stoul(argv[10]),std::stoul(argv[11]),std::stoull(argv[12]),out);
        else if ((mode=="wide-padic-cell" || mode=="wide-padic-cell-factor") && argc>=13 && argc<=16) {
            std::vector<PowerLiftModulus> powers;
            for (int i=12;i<argc;++i) {
                std::string token=argv[i];
                size_t colon=token.find(':');
                if (colon==std::string::npos) throw std::runtime_error("expected prime:exponent");
                U p=number(token.substr(0,colon)),exponent=number(token.substr(colon+1));
                if (p<2 || p>150000 || !exponent || exponent>63)
                    throw std::runtime_error("unsupported prime power");
                for (u32 divisor=2;U(divisor)*divisor<=p;++divisor)
                    if (p%divisor==0) throw std::runtime_error("expected a prime modulus factor");
                U value=capped_power(p,unsigned(exponent),UINT64_MAX);
                if (!value) throw std::runtime_error("individual prime power exceeds 64 bits");
                powers.push_back({u32(p),u64(value)});
            }
            wide_power_cell({number(argv[6]),u32(std::stoul(argv[7]))},{number(argv[8]),u32(std::stoul(argv[9]))},
                            std::stoul(argv[10]),number(argv[11]),powers,radical_table(1000000),out);
        }
        else if (mode == "lift" && argc == 8)
            lift_dataset(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),out);
        else if (mode == "mixed" && argc == 11)
            mixed_power(load(argv[2],std::stoull(argv[6]),std::stoull(argv[7])),0,
                        std::stoull(argv[7])-std::stoull(argv[6]),std::stoul(argv[8]),
                        std::stoul(argv[9]),std::stoul(argv[10]),out);
        else if (mode == "lambda" && argc == 8)
            lambda_values(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),out);
        else if (mode == "fold" && argc == 11)
            fold(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),
                 std::stoull(argv[9]),std::stoull(argv[10]),out);
        else if (mode == "crt" && argc == 16)
            crt_roots(std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                      std::stoul(argv[10]),std::stoul(argv[11]),std::stoull(argv[12]),std::stoull(argv[13]),
                      std::stoul(argv[14]),std::stoul(argv[15]),out);
        else if (mode == "norm" && argc == 11)
            quadratic_norm(std::stoi(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                           std::stoul(argv[10]),out);
        else if (mode == "constrained" && argc == 9)
            constrained(std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if ((mode == "cross" || mode == "cross-factor") && argc == 9)
            cross_residues(argv[2],argv[6],std::stoull(argv[7]),std::stoull(argv[8]),out);
        else if ((mode=="anchor-cross" || mode=="anchor-cross-factor") && argc==13)
            anchored_cross(argv[2],{number(argv[6]),u32(std::stoul(argv[7]))},
                {number(argv[8]),u32(std::stoul(argv[9]))},std::stoull(argv[10]),
                std::stoul(argv[11]),number(argv[12]),out);
        else if ((mode=="anchor-cross-batch" || mode=="anchor-cross-batch-factor") && argc==10)
            anchored_sweep(argv[2],std::stoull(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),number(argv[9]),out);
        else if ((mode=="anchor-gap" || mode=="anchor-gap-factor") && argc==15)
            anchored_gap(argv[2],{number(argv[6]),u32(std::stoul(argv[7]))},
                {number(argv[8]),u32(std::stoul(argv[9]))},std::stoull(argv[10]),
                std::stoul(argv[11]),number(argv[12]),number(argv[13]),std::stoul(argv[14]),out);
        else if (mode=="anchor-gap-exact" && argc==15)
            exact_anchored_gap(argv[2],{number(argv[6]),u32(std::stoul(argv[7]))},
                {number(argv[8]),u32(std::stoul(argv[9]))},std::stoull(argv[10]),
                std::stoul(argv[11]),number(argv[12]),number(argv[13]),std::stoul(argv[14]),out);
        else if (mode == "line" && argc == 14)
            modular_line(argv[2],argv[6],number(argv[7]),std::stoul(argv[8]),std::stoull(argv[9]),
                         std::stoul(argv[10]),std::stoul(argv[11]),std::stoull(argv[12]),std::stoull(argv[13]),out);
        else if (mode == "belyi" && argc == 9)
            belyi(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if (mode == "cubic" && argc == 9)
            cubic_crt(std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if (mode == "square-crt" && argc == 10)
            square_crt_sweep(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),number(argv[8]),std::stoul(argv[9]),out);
        else if (mode == "square-crt-batch" && argc == 10)
            square_crt_batch(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),number(argv[8]),std::stoul(argv[9]),out);
        else if (mode == "square-crt-cell" && argc == 16) {
            std::array<Entry,4> forced{};
            for (unsigned i=0;i<forced.size();++i)
                forced[i]={number(argv[8+2*i]),u32(std::stoul(argv[9+2*i]))};
            square_crt_cell(forced,number(argv[6]),std::stoul(argv[7]),out);
        }
        else if (mode == "variants" && argc == 9)
            pair_variants(argv[2],argv[6],std::stoull(argv[7]),std::stoull(argv[8]),out);
        else if ((mode == "round" || mode == "round-factor") && argc == 12)
            rounding(argv[2],argv[6],number(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                     std::stoull(argv[10]),std::stoull(argv[11]),out);
        else if (mode == "surd" && argc == 9)
            surd_sweep(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if (mode == "mixlat" && argc == 9)
            mixed_lattice(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),out);
        else if (mode == "exact-small" && argc == 13)
            exact_small(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                        std::stoul(argv[10]),std::stoul(argv[11]),number(argv[12]),out);
        else if ((mode=="liftfold" || mode=="liftfold-signed") && argc==11)
            lift_fold(argv[2],std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),
                      std::stoul(argv[9]),std::stoul(argv[10]),out,mode=="liftfold-signed");
        else if (mode == "powers" && argc == 11)
            power_families(argv[2],std::stoull(argv[6]),std::stoull(argv[7]),std::stoul(argv[8]),
                           std::stoul(argv[9]),std::stoul(argv[10])!=0,out);
        else if (mode=="gpu-cross-factor" && argc==10)
            cross_residues(argv[2],argv[6],std::stoull(argv[7]),std::stoull(argv[8]),out,argv[9]);
        else if (mode=="structured" && argc==15)
            structured_padic(std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
                             std::stoul(argv[10]),std::stoul(argv[11]),std::stoull(argv[12]),std::stoull(argv[13]),
                             std::stoul(argv[14]),out);
        else if ((mode=="rootcol" || mode=="rootcol-factor") && argc==13)
            power_collision(argv[2],argv[6],number(argv[7]),std::stoul(argv[8]),std::stoull(argv[9]),
                            std::stoul(argv[10]),std::stoul(argv[11]),std::stoul(argv[12]),out);
        else if (mode=="exact-rect" && argc==10)
            exact_rectangle(number(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),out);
        else if (mode=="exact-pair" && argc==9) {
            u32 ry=std::stoul(argv[8]);
            exact_rectangle(number(argv[6]),std::stoul(argv[7]),ry,u64(ry)+1,out,false);
        }
        else if (mode=="exact-gap" && argc==12)
            exact_gap(argv[2],argv[6],number(argv[7]),std::stoull(argv[8]),number(argv[9]),
                      std::stoull(argv[10]),std::stoull(argv[11]),out);
        else if ((mode=="fixed-support" || mode=="mandatory-support") && argc>=10) {
            std::vector<u32> support;
            for (int i=9;i<argc;++i) support.push_back(std::stoul(argv[i]));
            fixed_support(number(argv[6]),std::stoull(argv[7]),std::stoull(argv[8]),support,out,mode=="mandatory-support");
        }
        else if (mode=="extra-prime" && argc>=11) {
            std::vector<u32> support;
            for (int i=10;i<argc;++i) support.push_back(std::stoul(argv[i]));
            extra_prime(number(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),support,out);
        } else throw std::runtime_error("invalid search mode or argument count");
        double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::cerr << "tested " << out.considered << " reported " << out.reports << " seconds " << seconds << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return 1;
    }
}
