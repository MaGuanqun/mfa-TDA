// Field sampling, cap assembly and mesh-to-field checks for saved boundary meshes.
#include "../pipeline.h"
#include "../volume.h"
#include "../corrector.h"
#include <tbb/parallel_for.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/global_control.h>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>

using namespace fiber_surface;
namespace {
// Local binary stream used by cap_field.py. A signed int32 gives the batch
// size (negative requests derivatives), followed by native float64 xyz rows.
// Keep model/MPI diagnostics on their usual streams, separate from the reply.
void sample_field(const Field& field,int workers,const std::string& destination) {
    if(workers<1) throw std::invalid_argument("Expected a positive worker count");
    tbb::global_control limit(tbb::global_control::max_allowed_parallelism,workers);
    std::ofstream out(destination,std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    std::int32_t count;
    while(std::cin.read(reinterpret_cast<char*>(&count),sizeof(count))) {
        if(count==0 || count < -65536 || count > 65536)
            throw std::invalid_argument("Invalid field sample batch size");
        const int n=std::abs(count), stride=count<0 ? 8 : 2;
        std::vector<double> points(3*n),result(stride*n);
        if(!std::cin.read(reinterpret_cast<char*>(points.data()),points.size()*sizeof(double)))
            throw std::runtime_error("Truncated field sample coordinates");
        tbb::parallel_for(0,n,[&](int i) {
            const Vec x=Eigen::Map<const Vec>(points.data()+3*i);
            if(!field.box.contains(x)) throw std::invalid_argument("Field sample outside the staged box");
            double* row=result.data()+stride*i;
            Eigen::Map<Range> value(row);
            if(count>0) value=field.value(x);
            else {
                const auto sample=field.sample(x);
                value=sample.value;
                Eigen::Map<Eigen::Matrix<double,2,3,Eigen::RowMajor>> jacobian(row+2);
                jacobian=sample.jacobian;
                if(!jacobian.allFinite()) throw std::runtime_error("Nonfinite field gradient");
            }
            if(!value.allFinite()) throw std::runtime_error("Nonfinite field value");
        });
        out.write(reinterpret_cast<const char*>(result.data()),result.size()*sizeof(double)).flush();
    }
    if(!std::cin.eof() || std::cin.gcount()) throw std::runtime_error("Invalid field sample header");
}

void audit(const VolumeBoundary& surface,const Field& field,const RangeTriangle& query,const Options& options,
           const std::string& prefix,bool all_samples) {
    const auto& vertices=surface.mesh.vertices; const auto& faces=surface.mesh.triangles;
    const auto topology=marching_triangles::validate_mesh(vertices,faces,options.step*1e-8);
    std::cout<<topology.summary()<<std::endl;
    std::vector<double> cumulative;
    std::vector<unsigned> side_mask(vertices.size(),0);
    double area=0;
    for(size_t i=0;i<faces.size();++i) {
        const auto& f=faces[i];
        if(surface.patches[i]<=3) {
            area+=(vertices[f[1]]-vertices[f[0]]).cross(vertices[f[2]]-vertices[f[0]]).norm()/2;
            for(int id:f) side_mask[id]|=1u<<(surface.patches[i]-1);
        }
        cumulative.push_back(area);
    }
    if(!(area>0)) throw std::runtime_error("Empty side surface");
    size_t side_vertices=0,seam_tests=0,seam_failures=0;
    double max_vertex_residual=0,max_seam_residual=0,max_vertex_overshoot=0;
    for(size_t i=0;i<vertices.size();++i) {
        const unsigned mask=side_mask[i];
        if(!mask) continue;  // Cap-only and unused vertices have no range-side target.
        ++side_vertices;
        const Range value=field.value(vertices[i]);
        if(!value.allFinite()) throw std::runtime_error("Nonfinite field at a side vertex");
        for(int k=0;k<3;++k) {
            const unsigned side_bit=1u<<k;
            if(!(mask&side_bit)) continue;
            const auto& side=query.sides[k];
            const double tau=side.parameter(value);
            const double bounded=std::clamp(tau,0.,1.);
            max_vertex_overshoot=std::max(max_vertex_overshoot,std::abs(tau-bounded));
            if(mask==side_bit) {
                const Range q=side.a+bounded*side.d;
                max_vertex_residual=std::max(max_vertex_residual,(value-q).norm());
                break;
            }
            const unsigned corner_mask=(1u<<k)|(1u<<((k+2)%3));
            if((mask&corner_mask)!=corner_mask) continue;
            const double residual=(value-query.corners[k]).norm();
            ++seam_tests;
            if(residual>options.corner_residual_tolerance) ++seam_failures;
            max_seam_residual=std::max(max_seam_residual,residual);
        }
    }
    max_vertex_residual=std::max(max_vertex_residual,max_seam_residual);
    std::vector<double> distance,angle;
    std::mt19937 rng(331);
    std::uniform_real_distribution<double> uniform(0,1);
    int failed=0,overturned=0;
    constexpr int samples=20000;
    for(int k=0;k<samples;++k) {
        const size_t i=std::upper_bound(cumulative.begin(),cumulative.end(),uniform(rng)*area)-cumulative.begin();
        const auto& f=faces[i]; const int label=surface.patches[i];
        const Vec a=vertices[f[0]],ab=vertices[f[1]]-a,ac=vertices[f[2]]-a;
        const double u=std::sqrt(uniform(rng)),v=uniform(rng);
        const Vec x=a+u*((1-v)*ab+v*ac);
        const Vec g=-query.sides[label-1].gradient(field.jacobian(x));
        const double cosine=ab.cross(ac).normalized().dot(g.normalized());
        if(!std::isfinite(cosine)) throw std::runtime_error("Undefined sampled normal");
        angle.push_back(std::acos(std::clamp(cosine,-1.,1.))*180/std::acos(-1.));
        if(cosine<=0) ++overturned;
        Vec projected=x;
        if(correct_volume_sample(projected,label,field,query,options)) distance.push_back((projected-x).norm());
        else ++failed;
    }
    std::sort(distance.begin(),distance.end());std::sort(angle.begin(),angle.end());
    auto percentile=[](const std::vector<double>& values,double p) {
        if(values.empty())return std::string("null");
        std::ostringstream s;s<<std::setprecision(12)<<values[size_t(std::ceil(values.size()*p))-1];return s.str();
    };
    std::ofstream report(prefix+".json");
    report.exceptions(std::ios::failbit|std::ios::badbit);
    report<<std::setprecision(15)<<"{\n";
    if(all_samples) {
        // Only edges shared by different labels represent a corner fiber.
        // Near a fold, accurate endpoints alone can still span the wrong arc.
        std::map<Edge,unsigned> edge_labels;
        for(size_t i=0;i<faces.size();++i) {
            const int label=surface.patches[i];
            if(label>3) continue;
            for(int j=0;j<3;++j) {
                const int a=faces[i][j],b=faces[i][(j+1)%3];
                const unsigned common=side_mask[a]&side_mask[b];
                if(common & (common-1)) edge_labels[edge_key(a,b)]|=1u<<(label-1);
            }
        }
        size_t chord_sites=0,chord_failures=0,chord_free_projections=0;
        double max_chord_projection=0;
        for(const auto& [edge,labels]:edge_labels) for(int k=0;k<3;++k) {
            const unsigned mask=(1u<<k)|(1u<<((k+2)%3));
            if((labels&mask)!=mask) continue;
            const Vec &a=vertices[edge.first],&b=vertices[edge.second];
            const Vec direction=(b-a).normalized();
            Corrector solver(field,query.sides[k],options);
            for(double fraction:{.25,.5,.75}) {
                const Vec start=a+fraction*(b-a);
                Vec p=start;
                ++chord_sites;
                if(!solver.fiber(p,query.corners[k],direction,start,options.spatial_tolerance)) {
                    // The phase plane can be tangent to the fiber at a turn.
                    // A bounded minimum-norm solve still measures spatial distance.
                    p=start;
                    if(!solver.fiber_seed(p,query.corners[k]) || (p-start).norm()>options.spatial_tolerance) {
                        ++chord_failures;
                        continue;
                    }
                    ++chord_free_projections;
                }
                max_chord_projection=std::max(max_chord_projection,(p-start).norm());
            }
        }
        report<<"  \"seam_chord_sites\": "<<chord_sites<<", \"seam_chord_failures\": "<<chord_failures
              <<", \"seam_chord_free_projections\": "<<chord_free_projections
              <<", \"max_seam_chord_projection\": "<<max_chord_projection<<",\n";
        struct FaceChecks {
            size_t checked=0,failed=0,over_55=0;
            double max_angle=0,max_distance=0;
            size_t cap_sites=0,cap_failed=0,cap_wrong_plane=0;
            double cap_distance=0;
        };
        tbb::enumerable_thread_specific<FaceChecks> workers;
        tbb::parallel_for(size_t(0),faces.size(),[&](size_t i) {
            const int label=surface.patches[i];
            auto& checks=workers.local();
            const auto& t=faces[i];
            const Vec a=vertices[t[0]],b=vertices[t[1]],c=vertices[t[2]];
            if(label>3) {
                const int face=label-4,axis=face/2;
                const double plane=face%2?field.box.max[axis]:field.box.min[axis];
                if(a[axis]!=plane || b[axis]!=plane || c[axis]!=plane) ++checks.cap_wrong_plane;
                for(const Vec& x:volume_triangle_samples(a,b,c)) {
                    ++checks.cap_sites;
                    Vec p=x;
                    if(correct_volume_sample(p,label,field,query,options))
                        checks.cap_distance=std::max(checks.cap_distance,(p-x).norm());
                    else ++checks.cap_failed;
                }
                return;
            }
            const Vec normal=(b-a).cross(c-a).normalized();
            double worst=0;
            for(const Vec& x:volume_triangle_samples(a,b,c)) {
                const Vec g=-query.sides[label-1].gradient(field.jacobian(x));
                const double cosine=normal.dot(g.normalized());
                if(!std::isfinite(cosine)) throw std::runtime_error("Undefined field normal");
                ++checks.checked;
                worst=std::max(worst,std::acos(std::clamp(cosine,-1.,1.))*180/std::acos(-1.));
                Vec point=x;
                if(correct_volume_sample(point,label,field,query,options))
                    checks.max_distance=std::max(checks.max_distance,(point-x).norm());
                else ++checks.failed;
            }
            checks.max_angle=std::max(worst,checks.max_angle);
            if(worst>55) ++checks.over_55;
        });
        FaceChecks total;
        for(const auto& checks:workers) {
            total.checked+=checks.checked;
            total.failed+=checks.failed;
            total.over_55+=checks.over_55;
            total.max_angle=std::max(total.max_angle,checks.max_angle);
            total.max_distance=std::max(total.max_distance,checks.max_distance);
            total.cap_sites+=checks.cap_sites;
            total.cap_failed+=checks.cap_failed;
            total.cap_wrong_plane+=checks.cap_wrong_plane;
            total.cap_distance=std::max(total.cap_distance,checks.cap_distance);
        }
        report<<"  \"face_sites_checked\": "<<total.checked<<", \"face_sites_projection_failed\": "<<total.failed
              <<", \"faces_over_55_degrees\": "<<total.over_55<<", \"face_sites_max_angle\": "<<total.max_angle
              <<", \"face_sites_max_projection\": "<<total.max_distance<<",\n";
        report<<"  \"cap_sites_checked\": "<<total.cap_sites<<", \"cap_sites_projection_failed\": "<<total.cap_failed
              <<", \"cap_faces_off_plane\": "<<total.cap_wrong_plane<<", \"cap_max_projection\": "<<total.cap_distance<<",\n";
    }
    report<<"  \"triangles\": "<<faces.size()<<", \"vertices\": "<<vertices.size()
          <<", \"topology\": \""<<topology.summary()<<"\",\n  \"intersections_checked\": "
          <<(!topology.invalid_indices && !topology.degenerate_faces?"true":"false")
          <<", \"side_vertices_checked\": "<<side_vertices<<", \"max_vertex_range_residual\": "<<max_vertex_residual
          <<", \"max_vertex_overshoot\": "<<max_vertex_overshoot
          <<", \"seam_tests\": "<<seam_tests<<", \"seam_failures\": "<<seam_failures
          <<", \"max_seam_range_residual\": "<<max_seam_residual
          <<", \"side_area\": "<<area<<", \"samples\": "<<samples<<", \"failed_projections\": "<<failed
          <<", \"reversed_sample_normals\": "<<overturned<<",\n  \"projection_p95\": "<<percentile(distance,.95)
          <<", \"projection_max\": "<<percentile(distance,1)<<", \"normal_degrees_p95\": "<<percentile(angle,.95)
          <<", \"normal_degrees_max\": "<<percentile(angle,1)<<"\n}\n";
}
}

int main(int argc,char** argv) {
    try {
        if(argc!=5 && argc!=6)
            throw std::invalid_argument("Use: sample-field STAGES WORKERS OUTPUT, cap-sides STAGES SIDES.ply PREFIX, project-samples STAGES SAMPLES.txt PREFIX, or audit STAGES INPUT.ply PREFIX [--all-face-samples]");
        const auto config=read_config(argv[2]);
        if(config.curve.size()!=3 || !config.curve.closed()) throw std::invalid_argument("Expected a closed range triangle");
        const auto field=load_field(config,true);
        const std::string mode=argv[1],prefix=argv[4];
        if(mode=="sample-field" && argc==5) {
            sample_field(field.field,std::stoi(argv[3]),prefix);
            return 0;
        }
        RangeTriangle range(config.curve.point(0),config.curve.point(1),config.curve.point(2));
        VolumeBoundary boundary;
        if(mode=="project-samples" && argc==5) {
            std::ifstream input(argv[3]);
            if(!input) throw std::runtime_error("Cannot open sample list");
            std::ofstream out(prefix+".csv");
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out<<"patch,x,y,z,success,corrected_x,corrected_y,corrected_z,distance\n"<<std::setprecision(17);
            size_t count=0,failed=0;
            while(input>>std::ws && !input.eof()) {
                int patch;
                Vec point;
                if(!(input>>patch>>point[0]>>point[1]>>point[2]) || patch<1 || patch>9 || !point.allFinite())
                    throw std::runtime_error("Expected patch and three finite sample coordinates");
                Vec projected=point;
                const bool ok=correct_volume_sample(projected,patch,field.field,range,config.options);
                out<<patch<<','<<point[0]<<','<<point[1]<<','<<point[2]<<','<<ok<<','
                   <<projected[0]<<','<<projected[1]<<','<<projected[2]<<','<<(projected-point).norm()<<'\n';
                ++count;
                if(!ok) ++failed;
            }
            std::cout<<"Checked "<<count<<" supplied samples, failed "<<failed<<std::endl;
            return failed?2:0;
        }
        const bool all_samples=argc==6 && std::string(argv[5])=="--all-face-samples";
        if(mode=="cap-sides" && argc==5) {
            auto input=read_boundary_ply(argv[3],true);
            Result sides;
            sides.box_contact_triangles=input.box_contact_triangles;
            sides.mesh.vertices=std::move(input.mesh.vertices);
            sides.mesh.triangles=std::move(input.mesh.triangles);
            for(size_t i=0;i<sides.mesh.triangles.size();++i) {
                const int label=input.patches.at(i);
                if(label<1 || label>3) throw std::invalid_argument("cap-sides expects only side patches");
                sides.face_segments.push_back(label-1);
                std::swap(sides.mesh.triangles[i][1],sides.mesh.triangles[i][2]);
            }
            boundary=assemble_volume_boundary(field.field,range,config.options,std::move(sides));
            boundary.corner_components=input.corner_components;
            for(const auto& event:boundary.unresolved)
                std::cerr<<event.position.transpose()<<"  "<<event.reason<<'\n';
            write_boundary_ply(prefix+".ply",boundary,false);
            std::cout<<"Assembly events: "<<boundary.unresolved.size()<<std::endl;
            return boundary.unresolved.empty()?0:2;
        } else if(mode=="audit" && (argc==5 || all_samples)) boundary=read_boundary_ply(argv[3]);
        else throw std::invalid_argument("Unknown mode: "+mode);
        audit(boundary,field.field,range,config.options,prefix,all_samples);
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
