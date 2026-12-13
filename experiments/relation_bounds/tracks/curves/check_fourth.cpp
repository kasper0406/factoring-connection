// Verify a per-row lower bound on the private square divisor if a fifth
// row cancels all the private primes. See fourth-square.md for the proof.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using Z = mpz_class;
using Poly = std::vector<Z>;             // ascending powers of t = u-i
using Matrix = std::vector<Poly>;
constexpr int W = 65536;
const Z H = Z(1) << 80, bound = H+W;

Z power(const Z& z, int e) {
    Z v;
    mpz_pow_ui(v.get_mpz_t(), z.get_mpz_t(), e);
    return v;
}

// Eliminate the known roots 0 and -A, both outside 1 <= |t| <= bound.
// Any modulus with no root proves there is no integer root.
bool no_root(Poly p, const Z& A) {
    if (abs(A) <= bound) return false;
    while (!p.empty() && p.back() == 0) p.pop_back();
    if (p.empty()) return false;
    while (p.front() == 0) p.erase(p.begin());
    while (p.size() > 1) {
        Poly b = p;
        for (int j = int(b.size())-2; j >= 0; --j) b[j] -= A*b[j+1];
        if (b.front() != 0) break;
        b.erase(b.begin());
        p.swap(b);
    }
    if (p.size() == 1) return true;
    if (p.size() == 2)
        return p[0]%p[1] != 0 || abs(p[0]/p[1]) > bound;
    if (p.size() == 3) {
        Z disc = p[1]*p[1]-4*p[0]*p[2];
        if (!mpz_perfect_square_p(disc.get_mpz_t())) return true;
    }
    for (int q = 2; q <= 101; ++q) {
        std::vector<int> coeffs;
        for (const Z& z : p) coeffs.push_back(mpz_fdiv_ui(z.get_mpz_t(),q));
        bool found = false;
        for (int t = 0; t < q && !found; ++t) {
            int v = 0;
            for (auto it = coeffs.rbegin(); it != coeffs.rend(); ++it)
                v = (v*t+*it)%q;
            if (!v) found = true;
        }
        if (!found) return true;
    }
    return false;
}

// Check the coefficients of p(z-root) up to degree e-1.
bool vanishes(Poly p, const Z& root, const Z& c, int e) {
    for (int j = 0; j < e; ++j) {
        for (int k = int(p.size())-2; k >= j; --k) p[k] -= root*p[k+1];
        if (p[j]%power(c,e-j) != 0) return false;
    }
    return true;
}

// The only acceptance path. No assumption on the quality of reduction.
bool certificate(const Poly& p, const Z& c, const Z& A, int a, int m, int goal) {
    if (a < 0 || m < 1 || a > m || int(p.size()) < m || goal < 0) return false;
    Z norm = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it)
        norm = norm*bound+abs(*it);
    if (!norm || (power(bound,m-a)*norm << (goal*m)) > power(c,m)) return false;
    return vanishes(p,0,c,a) && vanishes(p,A,c,m) && no_root(p,A);
}

// Linear search by continued fractions, tracking the coefficient of A.
Poly line(const Z& c, const Z& A) {
    Z b=c, r=A%c, f=0, g=1;
    while (r > bound*abs(g)) {
        Z q = b/r;
        b -= q*r;
        b.swap(r);
        f -= q*g;
        f.swap(g);
    }
    if (b+bound*abs(f) < r+bound*abs(g)) return {b,f};
    return {r,g};
}

// Input is lower triangular, so its initial Gram-Schmidt vectors are
// multiples of the coordinate axes. Use fraction-free LLL as in check_rsa.py.
void reduce(Matrix& b) {
    int n = int(b.size());
    Poly d(n+1,1);
    Matrix l(n,Poly(n));
    for (int j = 0; j < n; ++j) {
        d[j+1] = d[j]*b[j][j]*b[j][j];
        for (int i = j+1; i < n; ++i) l[i][j] = d[j]*b[i][j]*b[j][j];
    }
    int k = 1;
    while (k < n) {
        for (int j = k-1; j >= 0; --j) {
            if (2*abs(l[k][j]) <= d[j+1]) continue;
            Z q = (abs(l[k][j])+d[j+1]/2)/d[j+1];
            if (l[k][j] < 0) q = -q;
            l[k][j] -= q*d[j+1];
            for (int i = 0; i < j; ++i) l[k][i] -= q*l[j][i];
            for (int i = 0; i < n; ++i) b[k][i] -= q*b[j][i];
        }
        const Z& v = l[k][k-1];
        Z next = d[k+1]*d[k-1]+v*v;
        if (4*next >= 3*d[k]*d[k]) {
            ++k;
            continue;
        }
        b[k-1].swap(b[k]);
        for (int i = 0; i < k-1; ++i) l[k][i].swap(l[k-1][i]);
        for (int i = k+1; i < n; ++i) {
            Z x = l[i][k-1], y = l[i][k];
            Z s = d[k-1]*y+v*x, t = d[k+1]*x-v*y;
            mpz_divexact(l[i][k-1].get_mpz_t(),s.get_mpz_t(),d[k].get_mpz_t());
            mpz_divexact(l[i][k].get_mpz_t(),t.get_mpz_t(),d[k].get_mpz_t());
        }
        mpz_divexact(d[k].get_mpz_t(),next.get_mpz_t(),d[k].get_mpz_t());
        k = std::max(1,k-1);
    }
}

Matrix candidates(const Z& c, const Z& A, int a, int m, int n) {
    Matrix b(n,Poly(n));
    Poly f(n);
    f[0] = 1;
    int left = a, right = m;
    for (int j = 0; j < n; ++j) {
        Z scale = power(c,std::max({left,right,0}));
        for (int i = 0; i <= j; ++i) b[j][i] = (scale*f[i]) << (80*i);
        if (j+1 < n) {
            Z add = 0;
            if (right > left && right > 0) {
                add = A;
                --right;
            } else {
                --left;
            }
            for (int i = j+1; i > 0; --i) f[i] = f[i-1]+add*f[i];
            f[0] *= add;
        }
    }
    reduce(b);
    for (Poly& p : b)
        for (int j = 1; j < n; ++j) p[j] >>= 80*j;
    return b;
}

int prove(int i, const Z& c, const Z& A, int goal, std::ostream* out) {
    auto accept = [&](const Poly& p, int a, int m) {
        if (!certificate(p,c,A,a,m,goal)) return false;
        if (out) {
            *out << i << ' ' << a << ' ' << m;
            for (const Z& z : p) *out << ' ' << z;
            *out << '\n';
        }
        return true;
    };
    if (accept(line(c,A),0,1)) return 0;
    int stage = 0;
    for (auto spec : {std::array<int,3>{0,1,3}, {1,2,6}, {1,3,8}}) {
        ++stage;
        auto [a,m,n] = spec;
        for (const auto& p : candidates(c,A,a,m,n))
            if (accept(p,a,m)) return stage;
    }
    return -1;
}

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) return 2;
    // These invalid certificates test the integer root and congruence checks.
    const Z big = bound+17;
    if (no_root({6,-5,1},big) || no_root({0,-5,1},big) || no_root({0},big)
        || no_root({bound,1},big) || !no_root({0,big,1},big) || vanishes({1,2},5,17,1)
        || !vanishes({25,10,1},5,17,2)) return 2;
    std::string label;
    Z n;
    int count = 0;
    while (std::cin >> label >> n) {
        if (n <= 0 || mpz_perfect_square_p(n.get_mpz_t())) return 2;
        const Z x = sqrt(n);
        if (x <= W) return 2;
        std::ifstream in(std::string(argv[1])+"/"+label);
        std::ofstream out;
        if (argc == 3) {
            out.open(std::string(argv[2])+"/"+label+".polys");
            if (!out) return 2;
        }
        // Set an explicit target after checking the private-part sizes.
        std::vector<Z> priv;
        int minbits = 1000000;
        for (int i = -W; i <= W; ++i) {
            int j;
            Z t;
            if (!(in >> j >> t) || i != j || t <= 0) return 2;
            Z r = abs((x+i)*(x+i)-n);
            if (!r || r%t != 0) return 2;
            priv.push_back(r/t);
            if (gcd(priv.back(),2*(x+i)) != 1) return 2;
            minbits = std::min(minbits,int(mpz_sizeinbase(priv.back().get_mpz_t(),2)));
        }
        int goal = label == "1024" ? 150 : (minbits-1)/2-96;
        std::array<int,4> stages{};
        for (int i = -W; i <= W; ++i) {
            int s = prove(i,priv[i+W],2*(x+i),goal,argc == 3 ? &out : nullptr);
            if (s < 0) {
                std::cerr << "unresolved " << label << ' ' << i << '\n';
                return 1;
            }
            ++stages[s];
        }
        if (argc == 3 && !out.flush()) return 2;
        std::cout << label << ' ' << goal;
        for (int v : stages) std::cout << ' ' << v;
        std::cout << std::endl;
        ++count;
    }
    return count ? 0 : 2;
}
