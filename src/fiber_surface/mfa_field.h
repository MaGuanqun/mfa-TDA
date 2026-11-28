#pragma once
#include "field.h"
#include "sample_cache.h"
#include "../isosurface/mfa_field.h"
#include <tbb/enumerable_thread_specific.h>

namespace fiber_surface {
inline Field mfa_field(std::shared_ptr<marching_triangles::MfaModel> first,
                       std::shared_ptr<marching_triangles::MfaModel> second, int variable1=0, int variable2=0) {
    auto f=std::make_shared<marching_triangles::MfaEvaluator>(std::move(first),variable1);
    auto g=std::make_shared<marching_triangles::MfaEvaluator>(std::move(second),variable2);
    f->enable_hessian(); g->enable_hessian();
    Field field;
    field.box.min=f->block().core_mins.cwiseMax(g->block().core_mins);
    field.box.max=f->block().core_maxs.cwiseMin(g->block().core_maxs);
    if ((field.box.max.array()<=field.box.min.array()).any())
        throw std::invalid_argument("The two MFA fields have no common physical box");
    using Evaluator=marching_triangles::MfaEvaluator;
    using Pair=std::pair<std::shared_ptr<Evaluator>,std::shared_ptr<Evaluator>>;
    auto workers=std::make_shared<tbb::enumerable_thread_specific<Pair>>([f,g] {
        return Pair{std::make_shared<Evaluator>(*f),std::make_shared<Evaluator>(*g)};
    });
    // FastVolPt and FastGrad can round values differently. Keep value-only
    // queries on FastVolPt regardless of cache contents or thread scheduling.
    field.value=[workers](const Vec& x) { auto& e=workers->local(); return Range(e.first->value(x),e.second->value(x)); };
    auto cache=std::make_shared<SampleCache>();
    field.value_jacobian=[workers,cache](const Vec& x) {
        if (auto cached=cache->find(x)) return *cached;
        auto& e=workers->local();
        FirstOrderSample result;
        result.jacobian.row(0)=e.first->gradient(x,&result.value[0]).transpose();
        result.jacobian.row(1)=e.second->gradient(x,&result.value[1]).transpose();
        cache->save(x,result);
        return result;
    };
    field.jacobian=[sample=field.value_jacobian](const Vec& x) { return sample(x).jacobian; };
    // On small polynomial patches, speculative decodes and TBB dispatch can
    // cost more than predicting the next edge directly.
    field.parallel_front_predictions=!(f->single_span_at_most_quadratic() &&
                                       g->single_span_at_most_quadratic());
    field.hessians=[workers](const Vec& x) { auto& e=workers->local(); return std::array<Hessian,2>{e.first->hessian(x),e.second->hessian(x)}; };
    return field;
}
} // namespace fiber_surface
