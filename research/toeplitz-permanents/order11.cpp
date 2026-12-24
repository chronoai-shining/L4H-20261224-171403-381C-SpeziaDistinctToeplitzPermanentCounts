#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

template <std::size_t N>
std::uint64_t permanent(const std::array<int, N>& diagonal) {
    std::array<std::array<int, N>, N> columns{};
    for (std::size_t j = 0; j < N; ++j)
        for (std::size_t i = 0; i < N; ++i)
            columns[j][i] = diagonal[i < j ? j - i : i - j];
    std::array<int, N> rows{};
    __int128 sum = 0;
    unsigned previous = 0;
    for (unsigned step = 1; step < (1U << N); ++step) {
        const unsigned gray = step ^ (step >> 1);
        const unsigned bit = gray ^ previous;
        const auto& chosen = columns[std::countr_zero(bit)];
        const int direction = (gray & bit) ? 1 : -1;
        __int128 product = 1;
        for (std::size_t i = 0; i < N; ++i) {
            rows[i] += direction * chosen[i];
            product *= rows[i];
        }
        sum += ((N + step) % 2 == 0) ? product : -product;
        previous = gray;
    }
    assert(sum > 0 && sum <= UINT64_MAX);
    return static_cast<std::uint64_t>(sum);
}

template <std::size_t N>
std::uint64_t subset_sum(const std::array<int, N>& diagonal) {
    std::array<std::uint64_t, 1U << N> partial{};
    partial[0] = 1;
    for (unsigned mask = 1; mask < partial.size(); ++mask) {
        const int row = std::popcount(mask) - 1;
        for (unsigned columns = mask; columns; columns &= columns - 1) {
            const int j = std::countr_zero(columns);
            const auto entry = diagonal[row < j ? j - row : row - j];
            partial[mask] += entry * partial[mask ^ (1U << j)];
        }
    }
    return partial.back();
}

template <std::size_t N>
void print(const std::array<int, N>& row) {
    for (int item : row) std::cout << ' ' << item;
}

template <std::size_t N>
std::uint64_t glynn(const std::array<int, N>& diagonal) {
    std::array<std::array<int, N>, N> columns{};
    std::array<int, N> rows{};
    for (std::size_t j = 0; j < N; ++j)
        for (std::size_t i = 0; i < N; ++i) {
            columns[j][i] = diagonal[i < j ? j - i : i - j];
            rows[i] += columns[j][i];
        }
    __int128 sum = 1;
    for (int value : rows) sum *= value;
    unsigned previous = 0;
    for (unsigned step = 1; step < (1U << (N - 1)); ++step) {
        const unsigned gray = step ^ (step >> 1);
        const unsigned changed = gray ^ previous;
        const auto& chosen = columns[std::countr_zero(changed) + 1];
        const int direction = (gray & changed) ? -2 : 2;
        __int128 product = 1;
        for (std::size_t i = 0; i < N; ++i) {
            rows[i] += direction * chosen[i];
            product *= rows[i];
        }
        sum += (step % 2 == 0) ? product : -product;
        previous = gray;
    }
    constexpr unsigned divisor = 1U << (N - 1);
    assert(sum % divisor == 0 && sum > 0 && sum / divisor <= UINT64_MAX);
    return static_cast<std::uint64_t>(sum / divisor);
}

template <std::size_t N>
std::array<int, N> at_index(std::uint32_t rank) {
    std::array<int, N> result{}, remaining{};
    std::iota(remaining.begin(), remaining.end(), 1);
    std::uint32_t factorial = 1;
    for (unsigned i = 2; i <= N; ++i) factorial *= i;
    for (std::size_t i = 0; i < N; ++i) {
        factorial /= N - i;
        auto selection = rank / factorial;
        rank %= factorial;
        result[i] = remaining[selection];
        std::move(remaining.begin() + selection + 1, remaining.end(), remaining.begin() + selection);
    }
    return result;
}

int main() {
    constexpr std::uint32_t count = 39916800;
    constexpr std::size_t n = 11;
    for (auto rank : {0U, 1U, 1729U, count / 2, count - 1}) {
        const auto row = at_index<n>(rank);
        assert(glynn(row) == permanent(row));
    }
    for (std::uint32_t i = 0; i < 512; ++i) {
        auto row = at_index<n>((std::uint64_t(i) * 104729 + 1618033) % count);
        assert(glynn(row) == subset_sum(row));
    }
    std::cout << "Independent subset dynamic program agreed on 512 ranks" << std::endl;
    std::array<int, n> row{};
    std::iota(row.begin(), row.end(), 1);
    std::vector<std::pair<std::uint64_t, std::uint32_t>> seen;
    seen.reserve(count);
    std::uint32_t rank = 0;
    do {
        seen.emplace_back(glynn(row), rank);
        ++rank;
        if (rank % 2000000 == 0) std::cout << rank << " checked" << std::endl;
    } while (std::next_permutation(row.begin(), row.end()));
    assert(seen.size() == count);
    std::sort(seen.begin(), seen.end());
    std::uint32_t ties = 0;
    for (std::size_t i = 1; i < seen.size(); ++i) {
        if (seen[i - 1].first == seen[i].first) {
            const auto first = at_index<n>(seen[i - 1].second);
            const auto second = at_index<n>(seen[i].second);
            const auto value = seen[i].first;
            assert(first != second && permanent(first) == value && permanent(second) == value);
            ++ties;
            std::cout << "Collision at " << value << ':';
            print(first);
            std::cout << " and";
            print(second);
            std::cout << '\n';
        }
    }
    std::cout << count - ties << " distinct permanents at order 11" << std::endl;
}
