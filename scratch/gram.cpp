#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

using Word = std::int64_t;
using Factor = std::int32_t;

static void check(bool condition) {
    if (!condition) throw std::runtime_error("integer Gram check failed");
}

static Word root(Word value) {
    check(value > 0 && value < (Word{1} << 61));
    Word lower = 0, upper = Word{1} << 31;
    while (upper - lower > 1) {
        Word middle = (lower + upper) / 2;
        if (middle * middle <= value) lower = middle;
        else upper = middle;
    }
    return lower;
}

static Word read_word() {
    Word value;
    check(std::fread(&value, sizeof(value), 1, stdin) == 1);
    return value;
}

int main() {
    Word count = read_word();
    check(count > 0 && count < 10000);
    int size = static_cast<int>(count);
    int stride = (size + 31) / 32 * 32;
    std::vector<Word> matrix(size * stride), squares(size), debt(size);
    std::vector<Factor> factors(size * stride);
    for (int row = 0; row < size; ++row) {
        Word entries = read_word();
        check(entries >= 0 && entries <= size);
        while (entries--) {
            Word column = read_word(), value = read_word();
            check(column >= row && column < size && -(Word{1}<<61) < value && value < (Word{1}<<61));
            matrix[row * stride + column] = value;
        }
    }
    constexpr int panel = 96;
    for (int start = 0; start < size; start += panel) {
        int stop = std::min(start + panel, size);
        for (int row = start; row < stop; ++row) {
            Word *values = matrix.data() + row * stride;
            Factor *current = factors.data() + row * stride;
            for (int prev = start; prev < row; ++prev) {
                const Factor *prior = factors.data() + prev * stride;
                Word multiplier = prior[row];
                if (multiplier) {
                    for (int col = row; col < size; ++col) values[col] -= multiplier * prior[col];
                }
            }
            Word pivot = values[row] - debt[row];
            Word reserve = 1 + (size - row) * root(pivot) / 2;
            Word diagonal = root(pivot - reserve);
            current[row] = static_cast<Factor>(diagonal);
            Word margin = pivot - diagonal * diagonal;
            for (int col = row + 1; col < size; ++col) {
                Word numerator = values[col] + diagonal / 2;
                Word value = numerator / diagonal - (numerator % diagonal < 0);
                check(-(Word{1}<<31) < value && value < (Word{1}<<31));
                current[col] = static_cast<Factor>(value);
                squares[col] += value * value;
                check(squares[col] < (Word{1} << 62));
                Word residual = std::abs(values[col] - diagonal * value);
                debt[col] += residual;
                margin -= residual;
            }
            check(margin > 0);
            check(std::fwrite(current + row, sizeof(Factor), size - row, stdout) == std::size_t(size - row));
        }
        for (int left = stop; left < size; left += 128) {
            int right = std::min(left + 128, size);
            for (int row = stop; row < right; ++row) {
                Word *values = matrix.data() + row * stride;
                for (int prev = start; prev < stop; ++prev) {
                    const Factor *prior = factors.data() + prev * stride;
                    Word multiplier = prior[row];
                    if (multiplier) {
                        for (int col = left; col < right; ++col) values[col] -= multiplier * prior[col];
                    }
                }
            }
        }
    }
    check(std::fflush(stdout) == 0);
}
