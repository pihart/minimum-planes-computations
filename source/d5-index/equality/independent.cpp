// Build with c++ -O3 -std=c++17 independent.cpp -o /tmp/d5-independent
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#ifdef NDEBUG
#error "Exact checks require assertions enabled"
#endif
using Mask = uint64_t;
using Row = std::array<int,10>;
using Action = std::array<int,40>;
using Matrix = std::array<std::array<int64_t,40>,40>;
std::array<Matrix,11> layers{};
std::array<int,11> powers{};
std::vector<Mask> anchored;

// At depth k the active matrix is det(G_k) times the Gram matrix
// of the candidate rows projected perpendicular to the chosen rows.
void visit(int depth, int first, int64_t determinant, Mask mask) {
    const auto &current = layers[depth];
    const int last = depth == 0 ? 0 : 40-(10-depth);
    for (int i=first; i<=last; ++i) {
        const int64_t next = current[i][i];
        if (next*powers[9-depth] < 4096) continue;
        Mask extended = mask | (Mask(1)<<i);
        if (depth==9) {
            if (next==4096) anchored.push_back(extended);
            continue;
        }
        auto &dest = layers[depth+1];
        for (int j=i+1; j<40; ++j)
            for (int l=j; l<40; ++l) {
                const int64_t numerator = next*current[j][l]-current[i][j]*current[i][l];
                assert(determinant > 0 && numerator % determinant == 0);
                dest[j][l] = numerator/determinant;
            }
        visit(depth+1,i+1,next,extended);
    }
}
Mask apply_action(Mask m, const Action &a) {
    Mask out=0;
    while (m) { int i=__builtin_ctzll(m); m &= m-1; out |= Mask(1)<<a[i]; }
    return out;
}
int main(){
    int edge[5][5]{}, count=0;
    for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) edge[i][j]=edge[j][i]=count++;
    std::vector<Row> rows;
    std::map<Row,int> index;
    for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) for(int k=j+1;k<5;k++)
        for(int s:{-1,1}) for(int t:{-1,1}){
            Row r{}; r[edge[i][j]]=1; r[edge[i][k]]=s; r[edge[j][k]]=t;
            index[r]=rows.size(); rows.push_back(r);
        }
    for(int i=0;i<40;i++) for(int j=i;j<40;j++) for(int k=0;k<10;k++)
        layers[0][i][j]+=rows[i][k]*rows[j][k];
    powers[0]=1; for(int k=1;k<=10;k++) powers[k]=3*powers[k-1];
    visit(0,0,1,0);
    std::vector<Action> generators;
    for(int g=0;g<5;g++){
        std::array<int,5> perm{0,1,2,3,4},sign{1,1,1,1,1};
        if(g<4) std::swap(perm[g],perm[g+1]); else sign[0]=-1;
        Action a{};
        for(int n=0;n<40;n++){
            Row r{};
            for(int i=0;i<5;i++) for(int j=i+1;j<5;j++)
                r[edge[perm[i]][perm[j]]]=sign[i]*sign[j]*(perm[i]<perm[j]?1:-1)*rows[n][edge[i][j]];
            if(*std::find_if(r.begin(),r.end(),[](int x){return x!=0;})<0)
                for(int &v:r) v=-v;
            a[n]=index.at(r);
        }
        generators.push_back(a);
    }
    std::set<Mask> seen;
    std::map<int,int> sizes;
    for(auto m:anchored) if(seen.insert(m).second){
        std::vector<Mask> queue{m};
        for(size_t k=0;k<queue.size();k++) for(const auto &a:generators){
            auto x=apply_action(queue[k],a);
            if(seen.insert(x).second) queue.push_back(x);
        }
        ++sizes[queue.size()];
    }
    assert(seen.size()==4*anchored.size());
    std::cout<<"anchored "<<anchored.size()<<" total "<<seen.size()<<"\n";
    for(auto [size,multiplicity]:sizes)
        std::cout<<"orbit size "<<size<<" multiplicity "<<multiplicity<<"\n";
}
