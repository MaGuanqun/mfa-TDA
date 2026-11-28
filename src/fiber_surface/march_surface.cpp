#include "extract.h"
#include "../isosurface/crack_closing.h"
#include <chrono>
#include <deque>
#include <iostream>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>

namespace fiber_surface {
Extractor::Extractor(Field field, Segment segment, Options options)
    : field_(std::move(field)), segment_(std::move(segment)), options_(options), corrector_(field_,segment_,options_) {
    options_.validate(field_,segment_);
}

Checkpoint Extractor::march(const Seeds& seeds, Result fibers) {
    const auto start=std::chrono::steady_clock::now();
    result_=std::move(fibers); pending_.clear(); fiber_uses_.clear();
    face_bins_.clear(); indexed_faces_=0;
    index_growth_=result_.mesh.triangles.empty() &&
        ((field_.box.max-field_.box.min)/options_.step).maxCoeff()<1e8;
    for (const auto& entry:result_.fiber_edges) {
        if (!result_.fibers[entry.second].complete) continue;
        int a=entry.first.first,b=entry.first.second;
        Vec mid=(result_.mesh.vertices[a]+result_.mesh.vertices[b])/2,t;
        const int endpoint=result_.fibers[entry.second].endpoint;
        if (!corrector_.tangent(result_.mesh.vertices[a],t) ||
            !corrector_.fiber(mid,endpoint ? segment_.b : segment_.a,t,mid,options_.step)) continue;
        const Jacobian j=field_.jacobian(mid);
        const Range inward=(endpoint ? -1. : 1.)*segment_.d/segment_.length;
        const Vec lift=j.transpose()*(j*j.transpose()).ldlt().solve(inward);
        if ((result_.mesh.vertices[b]-result_.mesh.vertices[a]).cross(segment_.gradient(j)).dot(lift)<0) std::swap(a,b);
        pending_[{a,b}]=entry.second;
    }
    fiber_uses_=pending_;
    if(index_growth_) index_vertices_and_fronts();
    grow(); stitch();
    for (const Vec& seed:seeds.surface) {
        if (result_.mesh.triangles.size()>=options_.max_triangles) break;
        ++result_.surface_seed_hits;
        if (covered(seed)) continue;
        if (seed_triangle(seed)) { grow(); stitch(); }
    }
    index_growth_=false; face_bins_.clear(); indexed_faces_=0;
    vertex_bins_.clear();vertex_fronts_.clear();fiber_vertex_.clear();
    result_.seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return {std::move(result_),std::move(pending_),std::move(fiber_uses_)};
}

Result Extractor::run() {
    const auto seeds=find_seeds(field_,segment_,options_);
    auto fibers=trace_endpoint_fibers(field_,segment_,options_,seeds);
    auto state=march(seeds,std::move(fibers));
    return finish(std::move(state)).result;
}

bool Extractor::intended(const Edge& e) const {
    return result_.fiber_edges.count(edge_key(e.first,e.second)) || result_.box_edges.count(edge_key(e.first,e.second));
}

bool Extractor::active(const Edge& e) const {
    return pending_.count(e) || (result_.mesh.boundary.count(e) && !intended(e));
}

std::vector<Edge> Extractor::fronts() const {
    std::vector<Edge> out;
    for (const auto& e:pending_) out.push_back(e.first);
    for (const auto& e:result_.mesh.boundary) if (!intended(e.first)) out.push_back(e.first);
    return out;
}

Extractor::Bin Extractor::vertex_bin(const Vec& point) const {
    Bin bin;
    for(int d=0;d<3;++d)
        bin[d]=int(std::floor((point[d]-field_.box.min[d])/(2*options_.step)));
    return bin;
}

void Extractor::index_vertices_and_fronts() {
    vertex_bins_.clear();
    vertex_fronts_.assign(result_.mesh.vertices.size(),{});
    fiber_vertex_.assign(result_.mesh.vertices.size(),false);
    for(size_t i=0;i<result_.mesh.vertices.size();++i)
        vertex_bins_[vertex_bin(result_.mesh.vertices[i])].push_back(int(i));
    for(const auto& [edge,id]:result_.fiber_edges)
        fiber_vertex_[edge.first]=fiber_vertex_[edge.second]=true;
    for(const Edge& edge:fronts()) {
        vertex_fronts_[edge.first].push_back(edge);
        vertex_fronts_[edge.second].push_back(edge);
    }
}

void Extractor::update_front(const Edge& edge) {
    const bool live=active(edge);
    for(int id:{edge.first,edge.second}) {
        auto& edges=vertex_fronts_[id];
        auto it=std::find(edges.begin(),edges.end(),edge);
        if(live && it==edges.end()) edges.push_back(edge);
        else if(!live && it!=edges.end()) edges.erase(it);
    }
}

std::vector<Edge> Extractor::incident_fronts(const Edge& edge) const {
    if(!index_growth_) return fronts();
    auto edges=vertex_fronts_[edge.first];
    const auto& end=vertex_fronts_[edge.second];
    edges.insert(edges.end(),end.begin(),end.end());
    // Match fronts(): ordered virtual edges first, then ordered mesh edges.
    std::sort(edges.begin(),edges.end(),[&](const Edge& a,const Edge& b) {
        return std::make_pair(!pending_.count(a),a)<std::make_pair(!pending_.count(b),b);
    });
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    return edges;
}

std::vector<int> Extractor::vertex_candidates(const Vec& point,double radius) const {
    std::vector<int> ids;
    const auto mid=vertex_bin(point);
    // Include one cell beyond the nominal radius so roundoff at a bin wall
    // cannot exclude a point. The caller applies the original distance test.
    const int pad=int(std::floor(radius/(2*options_.step)))+1;
    for(int x=mid[0]-pad;x<=mid[0]+pad;++x)
        for(int y=mid[1]-pad;y<=mid[1]+pad;++y)
            for(int z=mid[2]-pad;z<=mid[2]+pad;++z) {
                const auto it=vertex_bins_.find({x,y,z});
                if(it!=vertex_bins_.end()) ids.insert(ids.end(),it->second.begin(),it->second.end());
            }
    return ids;
}

Vec Extractor::gradient(const Vec& x) const { return segment_.gradient(field_.jacobian(x)); }

double Extractor::epsilon() const { return options_.step*1e-9; }

bool Extractor::nearby_face(const Vec& lo,const Vec& hi,const std::function<bool(const Triangle&)>& match) const {
    const auto& mesh=result_.mesh;
    auto full_scan=[&] {return std::any_of(mesh.triangles.begin(),mesh.triangles.end(),match);};
    const double width=4*options_.step;
    if((!index_growth_ && !index_stitch_faces_) || !lo.allFinite() || !hi.allFinite() || (hi-lo).maxCoeff()>12*width) return full_scan();
    auto bin=[&](const Vec& p) {
        Bin key{};
        for(int k=0;k<3;++k) key[k]=int(std::floor((p[k]-field_.box.min[k])/width));
        return key;
    };
    auto visit=[&](const Vec& a,const Vec& b,const auto& callback) {
        const Bin low=bin(a),high=bin(b);
        for(int x=low[0];x<=high[0];++x) for(int y=low[1];y<=high[1];++y)
            for(int z=low[2];z<=high[2];++z) if(callback(Bin{x,y,z})) return true;
        return false;
    };
    for(;indexed_faces_<mesh.triangles.size();++indexed_faces_) {
        const auto& t=mesh.triangles[indexed_faces_];
        const Vec &a=mesh.vertices[t[0]],&b=mesh.vertices[t[1]],&c=mesh.vertices[t[2]];
        visit(a.cwiseMin(b).cwiseMin(c),a.cwiseMax(b).cwiseMax(c),[&](const Bin& key) {
            face_bins_[key].push_back(indexed_faces_);return false;
        });
    }
    // Round the query outward at bin boundaries. The original predicates add
    // their tolerances to the opposite operand in some of their comparisons.
    const double inf=std::numeric_limits<double>::infinity();
    const Vec lower=lo.unaryExpr([&](double x){return std::nextafter(x,-inf);});
    const Vec upper=hi.unaryExpr([&](double x){return std::nextafter(x,inf);});
    if(!lower.allFinite() || !upper.allFinite() || (upper-lower).maxCoeff()>12*width) return full_scan();
    return visit(lower,upper,[&](const Bin& key) {
        const auto it=face_bins_.find(key);
        if(it!=face_bins_.end()) for(size_t i:it->second) if(match(mesh.triangles[i])) return true;
        return false;
    });
}

bool Extractor::geometry(const Triangle& t, bool delaunay, bool overlap) const {
    const auto& mesh=result_.mesh;
    const Vec &a=mesh.vertices[t[0]], &b=mesh.vertices[t[1]], &c=mesh.vertices[t[2]];
    const double longest=std::max({(b-a).norm(),(c-a).norm(),(c-b).norm()});
    const double shortest=std::min({(b-a).norm(),(c-a).norm(),(c-b).norm()});
    if (longest>2*options_.step || shortest<=epsilon()) return false;
    const Vec cross=(b-a).cross(c-a);
    if (cross.norm()<1e-8*longest*longest) return false;
    const Vec normal=cross.normalized();
    for (int k=0; k<3; ++k) {
        const Vec e1=mesh.vertices[t[(k+1)%3]]-mesh.vertices[t[k]], e2=mesh.vertices[t[(k+2)%3]]-mesh.vertices[t[k]];
        const double angle=std::acos(std::clamp(e1.normalized().dot(e2.normalized()),-1.,1.))*180/std::acos(-1.);
        if (angle<options_.min_angle_degrees) return false;
    }
    const double min_cos=std::cos(options_.max_normal_degrees*std::acos(-1.)/180);
    for (const int id:t) {
        const Vec& x=mesh.vertices[id];
        if (!field_.box.contains(x)) return false;
        const auto sample=field_.sample(x);
        if (!corrector_.member_value(sample.value,result_.info[id].endpoint) || std::abs(segment_.phi(sample.value))>options_.residual_tolerance*1.01) return false;
        const Vec g=segment_.gradient(sample.jacobian);
        if (!g.allFinite() || g.norm()<=options_.derivative_tolerance || normal.dot(g.normalized())<min_cos) return false;
    }
    // Sample the planar triangle itself. Projection would change the point being tested.
    const Vec centroid=face_centroid(mesh,t);
    if (!corrector_.member(centroid)) return false;
    for (const Vec& x:std::array<Vec,4>{edge_midpoint(mesh,t[0],t[1]),edge_midpoint(mesh,t[1],t[2]),
                                         edge_midpoint(mesh,t[2],t[0]),centroid}) {
        const Vec g=gradient(x);
        if (!g.allFinite() || g.norm()<=options_.derivative_tolerance || normal.dot(g.normalized())<min_cos) return false;
    }
    Vec center; double radius2=0;
    if (delaunay && !marching_triangles::circumcircle(a,b,c,center,radius2)) return false;
    const Vec pad=Vec::Constant(overlap ? std::max(epsilon(),longest*.5) : epsilon());
    Vec lo=a.cwiseMin(b).cwiseMin(c)-pad, hi=a.cwiseMax(b).cwiseMax(c)+pad;
    if(delaunay) {
        const Vec radius=Vec::Constant(std::sqrt(radius2)+epsilon());
        lo=lo.cwiseMin(center-radius); hi=hi.cwiseMax(center+radius);
    }
    return !nearby_face(lo,hi,[&](const Triangle& old) {
        if (&old==&t) return false; // Rechecking an existing face after a vertex move.
        if (marching_triangles::triangles_conflict(mesh.vertices,t,old,epsilon()) ||
            marching_triangles::triangles_conflict(mesh.vertices,old,t,epsilon())) return true;
        if (overlap && marching_triangles::surface_overlap(mesh.vertices,t,old,epsilon(),normal)) return true;
        if (!delaunay) return false;
        const Vec old_normal=(mesh.vertices[old[1]]-mesh.vertices[old[0]]).cross(mesh.vertices[old[2]]-mesh.vertices[old[0]]);
        if (old_normal.dot(normal)<=0) return false;
        bool shared=false;
        for (int i:old) {
            if (std::find(t.begin(),t.end(),i)!=t.end()) shared=true;
            else if ((mesh.vertices[i]-center).squaredNorm()<radius2*(1-1e-9)) return true;
        }
        return !shared &&
            (marching_triangles::closest_on_triangle(center,mesh.vertices[old[0]],mesh.vertices[old[1]],mesh.vertices[old[2]])-center).squaredNorm()<radius2*(1-1e-9);
    });
}

bool Extractor::insert(const Triangle& t, bool delaunay, bool overlap) {
    const auto& mesh=result_.mesh;
    if (mesh.triangles.size()>=options_.max_triangles || !mesh.topology_ok(t)) return false;
    for (int k=0; k<3; ++k) {
        const int u=t[k],v=t[(k+1)%3]; const Edge key=edge_key(u,v);
        if (intended(key) && mesh.edges.count(key)) return false;
        auto fiber=result_.fiber_edges.find(key);
        if (fiber!=result_.fiber_edges.end() && !pending_.count({v,u})) return false;
        // Traced boundary edges may only be consumed in their prescribed order.
        if (result_.info[u].fiber>=0 && result_.info[u].fiber==result_.info[v].fiber && fiber==result_.fiber_edges.end()) return false;
    }
    if (!geometry(t,delaunay,overlap)) return false;
    result_.mesh.add(t);
    for (int k=0; k<3; ++k) {
        const int a=t[k],b=t[(k+1)%3]; pending_.erase({b,a});
        if ((result_.info[a].faces & result_.info[b].faces) && !result_.fiber_edges.count(edge_key(a,b)))
            result_.box_edges.insert(edge_key(a,b));
        if(index_growth_) {update_front({a,b});update_front({b,a});}
    }
    return true;
}

int Extractor::vertex(const Vec& x, VertexInfo info) {
    const int id=int(result_.mesh.vertices.size());
    result_.mesh.vertices.push_back(x);result_.info.push_back(info);
    if(index_growth_) {
        vertex_bins_[vertex_bin(x)].push_back(id);vertex_fronts_.emplace_back();fiber_vertex_.push_back(false);
    }
    return id;
}

void Extractor::rollback_vertices(size_t n) {
    if(index_growth_) {
        for(size_t i=result_.mesh.vertices.size();i>n;--i) {
            auto it=vertex_bins_.find(vertex_bin(result_.mesh.vertices[i-1]));
            it->second.pop_back();
            if(it->second.empty()) vertex_bins_.erase(it);
        }
        vertex_fronts_.resize(n);fiber_vertex_.resize(n);
    }
    result_.mesh.vertices.resize(n); result_.info.resize(n);
}

bool Extractor::new_triangle(const Edge& e, const Vec& x) {
    // Join a nearby compatible front instead of creating almost coincident
    // vertices and leaving a strip too thin to triangulate later.
    bool too_close=false;
    std::set<int> nearby;
    const double radius=options_.step*.45;
    auto consider=[&](int id) {
        if(id!=e.first && id!=e.second && (result_.mesh.vertices[id]-x).norm()<radius) nearby.insert(id);
    };
    if(index_growth_) {
        for(int id:vertex_candidates(x,radius)) if(!vertex_fronts_[id].empty()) consider(id);
    } else {
        for(const auto& f:fronts()) {consider(f.first);consider(f.second);}
    }
    std::vector<std::pair<double,int>> ordered;
    for (int id:nearby) ordered.emplace_back((result_.mesh.vertices[id]-x).squaredNorm(),id);
    std::sort(ordered.begin(),ordered.end());
    for (const auto& candidate:ordered) {
        if (insert({e.second,e.first,candidate.second},false)) return true;
        if (candidate.first<.04*options_.step*options_.step) too_close=true;
    }
    if (too_close) return false;
    if(index_growth_) {
        for(int id:vertex_candidates(x,epsilon())) if((result_.mesh.vertices[id]-x).norm()<epsilon()) return false;
    } else {
        for(const auto& old:result_.mesh.vertices) if((old-x).norm()<epsilon()) return false;
    }
    const size_t n=result_.mesh.vertices.size();
    const int id=vertex(x,{-1,-1,field_.box.faces(x,epsilon())});
    if (insert({e.second,e.first,id},true)) return true;
    rollback_vertices(n); return false;
}

bool Extractor::clip(const Edge& e, const Vec& outside) {
    // Clip in oriented triangle order, then correct all new boundary points
    // simultaneously with their active box coordinates held fixed.
    struct ClipPoint { Vec x; int id=-1; unsigned faces=0; };
    std::vector<ClipPoint> polygon{{result_.mesh.vertices[e.second],e.second,result_.info[e.second].faces},
        {result_.mesh.vertices[e.first],e.first,result_.info[e.first].faces},{outside,-1,0}};
    for (int face=0; face<6; ++face) {
        const int d=face/2; const double limit=face%2 ? field_.box.max[d] : field_.box.min[d];
        auto inside=[&](const Vec& x) { return face%2 ? x[d]<=limit : x[d]>=limit; };
        std::vector<ClipPoint> next;
        for (size_t i=0; i<polygon.size(); ++i) {
            const auto& a=polygon[i]; const auto& b=polygon[(i+1)%polygon.size()];
            if (inside(a.x)) next.push_back(a);
            if (inside(a.x)!=inside(b.x)) {
                const double u=(limit-a.x[d])/(b.x[d]-a.x[d]);
                Vec x=a.x+u*(b.x-a.x); x[d]=limit;
                next.push_back({x,-1,(a.faces & b.faces) | (1u<<face)});
            }
        }
        polygon=std::move(next);
    }
    if (polygon.size()<3) return false;
    const size_t n=result_.mesh.vertices.size();
    std::vector<int> ids;
    for (auto p:polygon) {
        if (p.id<0) {
            p.faces |= field_.box.faces(p.x,epsilon()); field_.box.fix(p.x,p.faces);
            // Combined range/box events reuse the pretraced contact only.
            int existing=-1;
            auto try_vertex=[&](size_t i) {
                if (i>=n) return false;
                const auto& info=result_.info[i];
                if ((info.faces & p.faces)!=p.faces || (result_.mesh.vertices[i]-p.x).norm()>options_.step*.4) return false;
                Vec test=p.x;
                if (info.endpoint>=0) {
                    const Vec delta=result_.mesh.vertices[i]-p.x;
                    return delta.norm()<=options_.step*.25;
                }
                return corrector_.surface(test,options_.step,p.faces) && (test-result_.mesh.vertices[i]).norm()<epsilon();
            };
            if (index_growth_) {
                auto candidates=vertex_candidates(p.x,options_.step*.4);
                std::sort(candidates.begin(),candidates.end());
                for (int i:candidates) if (try_vertex(i)) { existing=i; break; }
            } else {
                for (size_t i=0; i<n; ++i) if (try_vertex(i)) { existing=int(i); break; }
            }
            if (existing>=0) p.id=existing;
            else {
                if (!corrector_.surface(p.x,options_.step,p.faces)) { rollback_vertices(n); return false; }
                const double s=segment_.parameter(field_.value(p.x));
                if (s<=0 || s>=1) { rollback_vertices(n); return false; }
                p.id=vertex(p.x,{-1,-1,p.faces});
            }
        }
        if (ids.empty() || ids.back()!=p.id) ids.push_back(p.id);
    }
    if (ids.size()>1 && ids.front()==ids.back()) ids.pop_back();
    if (ids.size()<3) { rollback_vertices(n); return false; }
    // Atomic polygon commit: rejected triangulations cannot leave half a clip.
    const size_t before=result_.mesh.triangles.size();
    std::map<Edge,int> consumed;
    std::set<Edge> new_box_edges;
    for (size_t i=1; i+1<ids.size(); ++i) {
        const Triangle triangle{ids[0],ids[i],ids[i+1]};
        // Only edges of earlier fan triangles can require rollback.
        if (i+2<ids.size()) for (int j=0; j<3; ++j) {
            const int a=triangle[j],b=triangle[(j+1)%3];
            const auto pending=pending_.find({b,a});
            if (pending!=pending_.end()) consumed.insert(*pending);
            const Edge key=edge_key(a,b);
            if (!result_.box_edges.count(key)) new_box_edges.insert(key);
        }
        if (!insert(triangle,false)) {
            if (indexed_faces_>before) {face_bins_.clear();indexed_faces_=0;}
            pending_.insert(consumed.begin(),consumed.end());
            for (const auto& key:new_box_edges) result_.box_edges.erase(key);
            while (result_.mesh.triangles.size()>before) {
                const Triangle last=result_.mesh.triangles.back();
                result_.mesh.pop_face();
                if (index_growth_) for (int j=0;j<3;++j) {
                    const int a=last[j],b=last[(j+1)%3];
                    update_front({a,b}); update_front({b,a});
                }
            }
            rollback_vertices(n);
            return false;
        }
    }
    return true;
}

bool Extractor::existing(const Edge& e, const Vec& target, bool boundary_only) {
    std::set<int> candidates;
    auto consider=[&](int id) {
        if(id!=e.first && id!=e.second && (!boundary_only || result_.info[id].endpoint>=0) &&
           (result_.mesh.vertices[id]-target).squaredNorm()<=4*options_.step*options_.step) candidates.insert(id);
    };
    if(index_growth_) {
        for(int id:vertex_candidates(target,2*options_.step))
            if(fiber_vertex_[id] || !vertex_fronts_[id].empty()) consider(id);
    } else {
        for(const auto& f:fronts()) {consider(f.first);consider(f.second);}
        for(const auto& f:result_.fiber_edges) {consider(f.first.first);consider(f.first.second);}
    }
    std::vector<std::pair<double,int>> ordered;
    for (int id:candidates)
        ordered.emplace_back((result_.mesh.vertices[id]-target).squaredNorm(),id);
    std::sort(ordered.begin(),ordered.end());
    for (const auto& pair:ordered) {
        if (insert({e.second,e.first,pair.second},false)) return true;
    }
    return false;
}

std::optional<Extractor::Prediction> Extractor::predict(const Edge& e, bool prefetch) const {
    const Vec a=result_.mesh.vertices[e.first],b=result_.mesh.vertices[e.second], edge=b-a;
    Vec mid=(a+b)/2;
    auto pending=pending_.find(e);
    if (pending!=pending_.end()) {
        Vec tangent; if (!corrector_.tangent(a,tangent)) return {};
        const auto& fiber=result_.fibers[pending->second];
        if (!corrector_.fiber(mid,fiber.endpoint ? segment_.b : segment_.a,tangent,mid,options_.step)) return {};
    } else if (!corrector_.surface(mid,options_.step,0,false)) return {};
    const Vec g=gradient(mid); Vec tangent=edge.cross(g);
    if (tangent.norm()<options_.derivative_tolerance*edge.norm()) return {};
    tangent.normalize();
    const Hessian h=segment_.hessian(field_.hessians(mid));
    if (!h.allFinite()) return {};
    const double curvature=std::abs(tangent.dot(h*tangent))/g.norm();
    Prediction p{mid,tangent,Vec::Zero(),curvature,-1,false};
    if (prefetch) project_trial(p,prediction_height(e,incident_fronts(e),curvature));
    if (prefetch && p.projected) {
        // Most edges add (b,a,trial). Warm the exact queries geometry() will
        // use, including its vertex-ID ordering for edge midpoints.
        for (const Vec& x:std::array<Vec,7>{a,b,p.trial,edge_midpoint(result_.mesh,e.first,e.second),
                 a+(p.trial-a)/2,b+(p.trial-b)/2,b+((a-b)+(p.trial-b))/3})
            if (field_.box.contains(x)) field_.sample(x);
    }
    return p;
}

double Extractor::prediction_height(const Edge& e, const std::vector<Edge>& incident, double curvature) const {
    const Vec a=result_.mesh.vertices[e.first],b=result_.mesh.vertices[e.second],edge=b-a;
    double previous=edge.norm(),next=edge.norm();
    for (const auto& f:incident) {
        if (f.second==e.first) previous=(result_.mesh.vertices[f.first]-a).norm();
        if (f.first==e.second) next=(result_.mesh.vertices[f.second]-b).norm();
    }
    double height=std::sqrt(3.)/2*(previous+edge.norm()+next)/3;
    if (height<options_.min_step) height=.75*height+.25*options_.min_step;
    // Curvature limits prediction; chord checks remain the acceptance test.
    if (curvature>0) height=std::min(height,std::sqrt(6*options_.spatial_tolerance/curvature));
    return std::min(height,options_.step*1.3);
}

void Extractor::project_trial(Prediction& p, double height) const {
    p.height=height;
    p.trial=p.mid+height*p.tangent;
    p.projected=height>=options_.min_step*.5 && field_.box.contains(p.trial) &&
                corrector_.surface(p.trial,height);
}

bool Extractor::advance(const Edge& e, Prediction p) {
    const auto incident=incident_fronts(e);
    const double height=prediction_height(e,incident,p.curvature);
    // Give existing feature samples first use before growing into their strip.
    if (existing(e,Vec(p.mid+height*p.tangent),true)) return true;
    if (height>=options_.min_step*.5) {
        // Earlier commits can change the neighboring edge lengths.
        if (height!=p.height) project_trial(p,height);
        if (p.projected) { if (new_triangle(e,p.trial)) return true; }
        else if (!field_.box.contains(p.trial) && clip(e,p.trial)) return true;
    }
    for (const auto& f:incident) {
        int id=-1;
        if (f.second==e.first) id=f.first;
        if (f.first==e.second) id=f.second;
        if (id>=0 && id!=e.first && id!=e.second && insert({e.second,e.first,id},true)) return true;
    }
    return false;
}

void Extractor::grow() {
    std::deque<Edge> queue; for (const auto& e:fronts()) queue.push_back(e);
    const size_t width=field_.value_jacobian && field_.parallel_front_predictions ?
        std::clamp(tbb::this_task_arena::max_concurrency(),1,64) : 1;
    std::vector<Edge> edges;
    std::vector<std::optional<Prediction>> proposals;
    while (!queue.empty() && result_.mesh.triangles.size()<options_.max_triangles) {
        edges.clear();
        while (!queue.empty() && edges.size()<width) {
            const Edge e=queue.front(); queue.pop_front();
            if (active(e)) edges.push_back(e);
        }
        proposals.resize(edges.size());
        auto prepare=[&](size_t i) { proposals[i]=predict(edges[i],edges.size()>1); };
        if (edges.size()==1) prepare(0);
        else tbb::parallel_for(size_t(0),edges.size(),prepare);
        // Only the ordered commit mutates the mesh or the advancing front.
        for (size_t k=0; k<edges.size() && result_.mesh.triangles.size()<options_.max_triangles; ++k) {
            const Edge e=edges[k];
            if (!proposals[k] || !active(e)) continue;
            const size_t before=result_.mesh.triangles.size();
            if (!advance(e,*proposals[k])) continue;
            const size_t after=result_.mesh.triangles.size();
            if (after/1000>before/1000)
                std::clog<<"Marching: "<<after<<" triangles (limit "<<options_.max_triangles<<")"<<std::endl;
            for (size_t i=before; i<after; ++i) {
                const auto t=result_.mesh.triangles[i];
                for (int j=0; j<3; ++j) if (active({t[j],t[(j+1)%3]})) queue.emplace_back(t[j],t[(j+1)%3]);
            }
        }
    }
}

bool Extractor::covered(const Vec& seed) const {
    const Vec g=gradient(seed);
    const Vec pad=Vec::Constant(options_.step*.6+epsilon());
    return nearby_face(seed-pad,seed+pad,[&](const Triangle& t) {
        const Vec &a=result_.mesh.vertices[t[0]],&b=result_.mesh.vertices[t[1]],&c=result_.mesh.vertices[t[2]];
        if ((b-a).cross(c-a).dot(g)<=0) return false;
        Vec nearest=marching_triangles::closest_on_triangle(seed,a,b,c);
        if ((nearest-seed).norm()>options_.step*.6) return false;
        return corrector_.surface(nearest,options_.spatial_tolerance*2) && (nearest-seed).norm()<options_.step*.2;
    });
}

bool Extractor::seed_triangle(const Vec& p) {
    const Vec normal=gradient(p).normalized(); Eigen::Index axis; normal.cwiseAbs().minCoeff(&axis);
    const Vec u=normal.cross(Vec::Unit(axis)).normalized(),v=normal.cross(u);
    for (double h=options_.step; h>=options_.min_step; h*=.5) {
        Vec a=p+h*u,b=p+h*(.5*u+std::sqrt(3.)/2*v);
        if (!corrector_.surface(a,h) || !corrector_.surface(b,h)) continue;
        const size_t n=result_.mesh.vertices.size();
        const int ia=vertex(p),ib=vertex(a),ic=vertex(b);
        if (insert({ia,ib,ic},false)) return true;
        rollback_vertices(n);
    }
    return false;
}
} // namespace fiber_surface
