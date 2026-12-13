// Read "label N floor_sqrt_N" from check_rsa.py --rows.
// Build one binary character matrix per input. No factorisation of rows.
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

constexpr int H = 4096, cols = 2*H + 1, words = (cols+63)/64;
using Bits = std::vector<std::uint64_t>;

int residue(const std::string& decimal, int p) {
    int r = 0;
    for (char c : decimal) r = (10*r + c-'0') % p;
    return r;
}

struct Matrix {
    std::string label, n, x;
    int rank = 0;
    std::vector<Bits> basis = std::vector<Bits>(cols);

    void append(int p, const std::vector<bool>& nonsquare) {
        int start = residue(x,p) + p - H;
        int r = (std::int64_t(start)*start + p - residue(n,p)) % p;
        int step = (2*start+1) % p;
        Bits row(words);
        for (int j = 0; j < cols; ++j) {
            if (r == 0) return;  // this prime is unusable
            row[j/64] |= std::uint64_t(nonsquare[r]) << (j%64);
            r += step;
            if (r >= p) r -= p;
            step += 2;
            if (step >= p) step -= p;
        }
        for (int i = 0; i < words; ++i) {
            while (row[i]) {
                int j = 64*i + __builtin_ctzll(row[i]);
                if (basis[j].empty()) {
                    basis[j].swap(row);
                    ++rank;
                    return;
                }
                for (int k = i; k < words; ++k) row[k] ^= basis[j][k];
            }
        }
    }
};

int main() {
    std::vector<Matrix> inputs;
    Matrix sample;
    while (std::cin >> sample.label >> sample.n >> sample.x)
        inputs.push_back(sample);
    if (inputs.empty()) return 2;
    auto remaining = inputs.size();
    int count = 0;
    for (int p = 10007; count < 12000 && remaining; p += 2) {
        bool prime = true;
        for (int d = 3; d*d <= p; d += 2)
            if (p%d == 0) { prime = false; break; }
        if (!prime) continue;
        ++count;
        std::vector<bool> nonsquare(p,true);
        for (int i = 1; i <= p/2; ++i)
            nonsquare[std::int64_t(i)*i % p] = false;
        for (auto& m : inputs) {
            if (m.rank == cols) continue;
            m.append(p,nonsquare);
            if (m.rank == cols) --remaining;
        }
    }
    for (const auto& m : inputs)
        std::cout << m.label << ' ' << m.rank << '\n';
    return remaining ? 1 : 0;
}
