#include "contours.h"
#include <iostream>
#include <limits>
void require(bool value,const char *message) {if(!value) throw std::runtime_error(message);}
int main() {
    try {
        MeshSurfaceTriangle slope{{{{0,0,-.25},{1,0,.25},{0,1,-.25}}}};
        const auto lines=buildContours({slope});
        require(lines.size()==5,"Negative/positive contour levels missing");
        for(size_t i=0;i<lines.size();++i) {
            const auto &s=lines[i];const double z=(double(i)-2)/10.;
            require(std::abs(s.a[2]-z)<1e-12&&s.a[2]==s.b[2],"Contour is not horizontal at a 0.1 m level");
            require(std::abs(s.a[2]-(.5*s.a[0]-.25))<1e-12&&std::abs(s.b[2]-(.5*s.b[0]-.25))<1e-12,"Endpoint left the analytic surface");
            require(s.a[0]>=0&&s.a[1]>=0&&s.a[0]+s.a[1]<=1+1e-12&&s.b[0]+s.b[1]<=1+1e-12,"Contour escaped triangle");
        }
        MeshSurfaceTriangle flat{{{{0,0,.1},{1,0,.1},{0,1,.1}}}};
        require(buildContours({flat}).empty(),"Flat triangle emitted arbitrary mesh edges");
        MeshSurfaceTriangle tangent{{{{0,0,0},{1,0,.15},{0,1,.15}}}};
        const auto vertex=buildContours({tangent});require(vertex.size()==1&&std::abs(vertex[0].a[2]-.1)<1e-12,"Zero-length vertex tangency emitted");
        MeshSurfaceTriangle isolated=slope;for(auto &p:isolated.vertices) p[0]+=10;
        const auto separate=buildContours({slope,isolated});require(separate.size()==10,"Disconnected surfaces changed contour count");
        for(const auto &s:separate) require(std::abs(s.a[0]-s.b[0])<1e-12,"Disconnected triangles were bridged");
        flat.vertices[0][2]=std::numeric_limits<double>::quiet_NaN();bool rejected=false;
        try {buildContours({flat});} catch(const std::runtime_error &) {rejected=true;}
        require(rejected,"Nonfinite input accepted");require(buildContours({}).empty(),"Empty input failed");
        std::cout<<"PASS: analytic slope, 0.1 m levels, negative Z, flat/tangent cases, gaps and invalid input\n";
    } catch(const std::exception &e) {std::cerr<<e.what()<<'\n';return 1;}
}
