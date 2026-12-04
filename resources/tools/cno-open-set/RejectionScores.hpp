#pragma once

#include "core/classifier/FeatureTransformation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>

namespace cno_research {

inline constexpr std::array<std::size_t, 5> kRejectionNeighbors{1, 3, 5, 10, 15};
using Distances = std::array<double, kRejectionNeighbors.size()>;
using ClassScores = std::array<Distances, 3>;
struct Nonconformities { ClassScores geometry{}, signal{}, integrated{}; };

inline double SquaredGap(double left, double right)
{
    const auto gap = left - right;
    const auto squared = gap * gap;
    if (!std::isfinite(squared) || (gap != 0. && squared < std::numeric_limits<double>::min()))
        throw std::runtime_error("Class-conditional squared coordinate gap exceeds binary64 limits");
    return squared;
}

class NearestDistances
{
public:
    void Add(double distance)
    {
        if (!std::isfinite(distance))
            throw std::runtime_error("Nonfinite class-conditional squared distance");
        if (m_size == m_heap.size())
        {
            if (distance >= m_heap.front()) return;
            std::pop_heap(m_heap.begin(), m_heap.end());
            m_heap.back() = distance;
        }
        else m_heap[m_size++] = distance;
        std::ranges::push_heap(std::span(m_heap).first(m_size), std::less<>{});
    }

    Distances Means()
    {
        if (m_size != m_heap.size()) throw std::runtime_error("Insufficient references for class-conditional m=15");
        std::ranges::sort_heap(m_heap);
        Distances means{};
        std::size_t next{};
        double sum{};
        for (std::size_t i = 0; i < m_heap.size(); ++i)
        {
            sum += m_heap[i];
            if (!std::isfinite(sum)) throw std::runtime_error("Nonconformity sum overflow");
            if (i + 1 == kRejectionNeighbors[next])
                means[next++] = sum / static_cast<double>(i + 1);
        }
        return means;
    }

private:
    std::array<double, kRejectionNeighbors.back()> m_heap{};
    std::size_t m_size{};
};

inline Nonconformities Score(const rhbm_gem::core::classifier::FeatureVector & query,
    std::span<const rhbm_gem::core::classifier::FeatureVector> references,
    std::span<const std::size_t> labels, bool with_signal)
{
    std::array<NearestDistances, 3> geometry, integrated, signal;
    for (std::size_t j = 0; j < references.size(); ++j)
    {
        const auto & reference = references[j];
        const auto label = labels[j];
        const auto g = SquaredGap(query[0], reference[0]) + SquaredGap(query[1], reference[1]);
        geometry[label].Add(g);
        if (!with_signal) continue;
        double own{}, joint = g;
        for (std::size_t axis = 2; axis < query.size(); ++axis)
        {
            const auto squared = SquaredGap(query[axis], reference[axis]);
            own += squared;
            joint += squared;
        }
        signal[label].Add(own);
        integrated[label].Add(joint);
    }
    Nonconformities result;
    for (std::size_t label = 0; label < geometry.size(); ++label)
    {
        result.geometry[label] = geometry[label].Means();
        if (with_signal)
        {
            result.integrated[label] = integrated[label].Means();
            result.signal[label] = signal[label].Means();
        }
    }
    return result;
}

} // namespace cno_research
