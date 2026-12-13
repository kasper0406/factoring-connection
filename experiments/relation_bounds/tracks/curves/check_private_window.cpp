// Certify private odd valuations of quadratic residuals using a product tree.
// g++ -O3 -std=c++17 check_private_window.cpp -lgmpxx -lgmp
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

using Z = mpz_class;
using Rows = std::vector<Z>;

Z private_part(Z a, const Z& others) {
    // A single gcd need not remove repeated powers of a shared prime.
    Z g;
    mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), others.get_mpz_t());
    while (g != 1) {
        mpz_divexact(a.get_mpz_t(), a.get_mpz_t(), g.get_mpz_t());
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), g.get_mpz_t());
    }
    return a;
}

Rows private_parts(Rows leaves) {
    std::vector<Rows> levels;
    levels.push_back(std::move(leaves));
    while (levels.back().size() > 1) {
        const auto& lower = levels.back();
        Rows upper((lower.size()+1)/2);
        for (size_t i = 0; i < lower.size(); i += 2) {
            upper[i/2] = lower[i];
            if (i+1 < lower.size()) upper[i/2] *= lower[i+1];
        }
        levels.push_back(std::move(upper));
    }
    Rows rem = std::move(levels.back());
    levels.pop_back();
    while (!levels.empty()) {
        auto& below = levels.back();
        Rows child(below.size());
        for (size_t i = 0; i < below.size(); ++i) {
            child[i] = rem[i/2] % (below[i]*below[i]);
            if (levels.size() == 1) {
                mpz_divexact(child[i].get_mpz_t(), child[i].get_mpz_t(), below[i].get_mpz_t());
                child[i] = private_part(std::move(below[i]), child[i]);
            }
        }
        rem.swap(child);
        levels.pop_back();
    }
    return rem;
}

int main(int argc, char** argv) {
    const int h = argc == 1 ? 65536 : std::stoi(argv[1]);
    const bool shared = argc == 3 && std::string(argv[2]) == "--shared";
    if (argc > 2 + int(shared) || h < 1 || h > 10000000) return 2;
    if (private_parts({8, 6, 25, 77, 4}) != Rows{1, 3, 25, 77, 1}) return 2;
    std::string label;
    Z n;
    int count = 0;
    bool ok = true;
    while (std::cin >> label >> n) {
        if (n <= 0 || mpz_perfect_square_p(n.get_mpz_t())) return 2;
        const Z x = sqrt(n);
        Rows rows(2*h+1);
        for (int i = -h; i <= h; ++i) rows[i+h] = abs((x+i)*(x+i)-n);
        Rows pieces = shared ? private_parts(rows) : private_parts(std::move(rows));
        size_t covered = 0, min_bits = mpz_sizeinbase(n.get_mpz_t(), 2);
        for (const Z& a : pieces) {
            covered += !mpz_perfect_square_p(a.get_mpz_t());
            min_bits = std::min(min_bits, mpz_sizeinbase(a.get_mpz_t(), 2));
        }
        if (shared) {
            if (count) return 2;  // one input per file
            for (int j = 0; j < 2*h+1; ++j)
                std::cout << j-h << ' ' << rows[j]/pieces[j] << '\n';
        } else {
            std::cout << label << ' ' << h << ' ' << covered << ' ' << min_bits << std::endl;
        }
        ok &= covered == pieces.size();
        ++count;
    }
    return count && ok ? 0 : 1;
}
