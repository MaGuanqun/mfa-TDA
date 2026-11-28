#pragma once
#include "field.h"
#include <mutex>

namespace fiber_surface {
// Adjacent triangles, Newton corrections and prospective front edges often
// visit identical points. Each field owns its cache. Concurrent misses may
// compute the same sample using independent evaluation workspaces.
class SampleCache {
    struct Entry {
        Vec point;
        std::optional<FirstOrderSample> sample;
    };
    std::array<Entry,65536> entries_;
    std::array<std::mutex,256> locks_;
    size_t slot(const Vec& point) const {
        size_t h=0;
        for (int d=0; d<3; ++d)
            h ^= std::hash<double>{}(point[d])+0x9e3779b9+(h<<6)+(h>>2);
        return h % entries_.size();
    }
public:
    std::optional<FirstOrderSample> find(const Vec& point) {
        const size_t i=slot(point);
        std::lock_guard<std::mutex> lock(locks_[i % locks_.size()]);
        const auto& entry=entries_[i];
        if (entry.sample && entry.point==point) return entry.sample;
        return {};
    }
    void save(const Vec& point,const FirstOrderSample& sample) {
        const size_t i=slot(point);
        std::lock_guard<std::mutex> lock(locks_[i % locks_.size()]);
        entries_[i]={point,sample};
    }
};
} // namespace fiber_surface
