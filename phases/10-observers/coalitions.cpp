// Exact independent coalition census, C++17 (GCC/Clang __uint128_t).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std; using U=__uint128_t;
int hi(U x){auto a=(uint64_t)(x>>64);return a?127-__builtin_clzll(a):63-__builtin_clzll((uint64_t)x);}
int pop(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int rk(const vector<U>& rows,U mask){U p[108]={};int r=0;for(U x:rows){x&=mask;while(x){int i=hi(x);if(p[i])x^=p[i];else{p[i]=x;++r;break;}}}return r;}
int main(){set<array<int,4>> rs;for(int i=0;i<4;i++){array<int,4> a{};a[i]=1;rs.insert(a);for(int j=i+1;j<4;j++)for(int s:{-1,1}){a={};a[i]=1;a[j]=s;rs.insert(a);}}for(int s:{-1,1})for(int t:{-1,1})for(int u:{-1,1})rs.insert({1,s,t,u});vector<array<int,4>> rays(rs.begin(),rs.end());int n=rays.size();assert(n==24);vector<pair<int,int>> E;int idx[24][24];uint32_t N[24]={};for(int i=0;i<n;i++){N[i]|=1u<<i;for(int j=i+1;j<n;j++){int d=0;for(int k=0;k<4;k++)d+=rays[i][k]*rays[j][k];idx[i][j]=-1;if(!d){idx[i][j]=E.size();E.push_back({i,j});N[i]|=1u<<j;N[j]|=1u<<i;}}}assert(E.size()==108);U all=(U(1)<<108)-1;vector<U> tri;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)if(idx[i][j]>=0&&idx[i][k]>=0&&idx[j][k]>=0)tri.push_back((U(1)<<idx[i][j])|(U(1)<<idx[i][k])|(U(1)<<idx[j][k]));assert(tri.size()==96&&rk(tri,all)==72);U balls[24]={};for(int v=0;v<n;v++)for(int i=0;i<108;i++){auto [a,b]=E[i];if((N[v]>>a&1)&&(N[v]>>b&1))balls[v]|=U(1)<<i;}
for(int k=1;k<=24;k++){map<int,long long> h;vector<int> wit;vector<int> S(k);auto rec=[&](auto&& self,int start,int d,U cov)->void{if(d==k){int p[24];for(int i=0;i<n;i++)p[i]=i;auto root=[&](int a){while(a!=p[a])a=p[a];return a;};int c=n;U x=cov;while(x){int e=hi(x);x^=U(1)<<e;auto [a,b]=E[e];a=root(a);b=root(b);if(a!=b){p[a]=b;--c;}}int r=pop(cov)-n+c-72+rk(tri,all^cov);assert(r>=0&&r<=13);++h[r];if(r==13&&wit.empty())wit=S;return;}for(int i=start;i<=n-(k-d);i++){S[d]=i;self(self,i+1,d+1,cov|balls[i]);}};rec(rec,0,0,0);cout<<k;for(auto [r,c]:h)cout<<" "<<r<<":"<<c;cout<<" witness";for(int i:wit)cout<<" "<<i;cout<<endl;if(!wit.empty())break;}
}
