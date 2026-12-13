// Read "label N" on stdin and the corresponding --shared files from argv[1].
// An exact screen for squarefree parts <= 2^32. Collisions fail the screen.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using Z = mpz_class;
constexpr int radius = 65536;
constexpr U cap = U(radius)*radius;
constexpr unsigned shift = 43;
constexpr U size = U(1) << 19;
constexpr int bits = 64;

struct Characters {
    std::array<unsigned, bits> q{};
    std::array<std::array<unsigned char, 1024>, bits> squares{};

    explicit Characters(const std::vector<unsigned>& primes) {
        for (int k = 0; k < bits; ++k) {
            unsigned p = q[k] = primes.at(k+1);  // odd primes
            if (p >= squares[k].size()) throw std::logic_error("table size");
            for (unsigned i = 1; i < p; ++i) squares[k][i*i%p] = 1;
        }
    }

    U big(const Z& a) const {
        U key = 0;
        for (int k = 0; k < bits; ++k) {
            unsigned r = mpz_fdiv_ui(a.get_mpz_t(), q[k]);
            if (!r) throw std::logic_error("nonunit at auxiliary prime");
            key = 2*key + squares[k][r];
        }
        return key;
    }

    U small(unsigned a) const {
        U key = 0;
        for (int k = 0; k < bits; ++k)
            key = 2*key + squares[k][a%q[k]];
        return key;
    }
};

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::vector<unsigned> primes;
    for (unsigned i = 2; i <= radius; ++i) {
        bool prime = true;
        for (unsigned p : primes) {
            if (p*p > i) break;
            if (i%p == 0) { prime = false; break; }
        }
        if (prime) primes.push_back(i);
    }
    Characters chi(primes);
    if (chi.big(Z(65537)*65539*65539) != chi.small(65537)) return 2;
    std::vector<U> keys;
    std::string label;
    Z n;
    while (std::cin >> label >> n) {
        std::ifstream in(std::string(argv[1]) + "/" + label);
        if (n <= 0) return 2;
        const Z x = sqrt(n);
        for (int i = -radius; i <= radius; ++i) {
            int index;
            Z t;
            if (!(in >> index >> t) || index != i || t <= 0) return 2;
            Z a = abs((x+i)*(x+i)-n);
            if (a%t != 0) return 2;
            Z c = a/t;
            if (mpz_perfect_square_p(c.get_mpz_t())) return 2;
            keys.push_back(chi.big(c));
        }
        if (in >> label) return 2;
    }
    if (keys.empty()) return 2;
    std::sort(keys.begin(), keys.end());
    // A prefix directory only accelerates exact membership queries.
    std::vector<unsigned> start((U(1) << (bits-shift))+1);
    for (U k : keys) ++start[(k >> shift)+1];
    for (size_t j = 1; j < start.size(); ++j) start[j] += start[j-1];

    U hits = 0, tested = 0;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) reduction(+:hits,tested)
    #endif
    for (U left = 0; left < cap; left += size) {
        std::vector<unsigned char> possible(size, 1);
        for (U p : primes) {
            for (U j = ((left+p-1)/p)*p; j < left+size; j += p)
                possible[j-left] = 0;
        }
        for (U i = 0; i < size; ++i) {
            if (!possible[i] || left+i <= radius) continue;
            ++tested;
            U k = chi.small(unsigned(left+i));
            U b = k >> shift;
            hits += std::binary_search(keys.begin()+start[b], keys.begin()+start[b+1], k);
        }
    }
    std::cout << "rows " << keys.size() << " primes " << tested
              << " matching primes " << hits << '\n';
    return hits ? 1 : 0;
}
