/* Censo propio de coaliciones (Claude): r(S) = rango(T + Z_S) − rango(T), con Z_S generado por los ciclos fundamentales
   de un bosque generador de E_S (unión de las aristas de las bolas). Algoritmo distinto de la fórmula de proyección de GPT.
   Además registra si r(S)=13 coincide con E_S = E (todas las aristas cubiertas). */
#include <stdio.h>
#include <string.h>
typedef unsigned __int128 u128;
int m, nt, eu[128], ev[128], ballsz[24], ball[24][128];
u128 tri[200], Tb[128]; int Tpiv[128], nT = 0;
static int lead(u128 x){ for(int b=127;b>=0;b--) if((x>>b)&1) return b; return -1; }
static int insert(u128 *B, int *P, int *n, u128 x){ /* reducción gaussiana con pivote = bit más alto */
  for(int k=0;k<*n;k++) if((x>>P[k])&1) x ^= B[k];
  if(!x) return 0; int p = lead(x);
  for(int k=0;k<*n;k++) if((B[k]>>p)&1) B[k]^=x;
  B[*n]=x; P[*n]=p; (*n)++; return 1; }
int main(void){
  FILE *f=fopen("peres.txt","r"); fscanf(f,"%d %d",&m,&nt);
  for(int k=0;k<m;k++) fscanf(f,"%d %d",&eu[k],&ev[k]);
  for(int k=0;k<nt;k++){ int a,b,c; fscanf(f,"%d %d %d",&a,&b,&c); tri[k]=((u128)1<<a)|((u128)1<<b)|((u128)1<<c); }
  for(int v=0;v<24;v++){ fscanf(f,"%d",&ballsz[v]); for(int k=0;k<ballsz[v];k++) fscanf(f,"%d",&ball[v][k]); }
  for(int k=0;k<nt;k++) insert(Tb,Tpiv,&nT,tri[k]);
  printf("rango(T) = %d\n", nT);
  long hist[8][14]; memset(hist,0,sizeof hist); long full_cover[8]={0}, r13_cover=0, r13=0, cover_not13=0;
  int S[8]; long count=0; int best_first[7]={-1};
  for(int s=1;s<=7;s++){
    for(int i=0;i<s;i++) S[i]=i;
    while(1){
      u128 ES=0; for(int i=0;i<s;i++) for(int k=0;k<ballsz[S[i]];k++) ES|=(u128)1<<ball[S[i]][k];
      /* bosque generador por BFS sobre E_S; vector de camino a la raíz para cada vértice */
      int adjn[24], adjl[24][24], adje[24][24]; memset(adjn,0,sizeof adjn);
      for(int k=0;k<m;k++) if((ES>>k)&1){ adjl[eu[k]][adjn[eu[k]]]=ev[k]; adje[eu[k]][adjn[eu[k]]++]=k; adjl[ev[k]][adjn[ev[k]]]=eu[k]; adje[ev[k]][adjn[ev[k]]++]=k; }
      int seen[24]; u128 path[24]; memset(seen,0,sizeof seen); u128 treeE=0;
      for(int r0=0;r0<24;r0++){ if(seen[r0]) continue; int q[24],h=0,t=0; q[t++]=r0; seen[r0]=1; path[r0]=0;
        while(h<t){ int u=q[h++]; for(int a=0;a<adjn[u];a++){ int w=adjl[u][a]; if(!seen[w]){ seen[w]=1; path[w]=path[u]^((u128)1<<adje[u][a]); treeE|=(u128)1<<adje[u][a]; q[t++]=w; } } } }
      u128 B[128]; int P[128], n=0; for(int k=0;k<nT;k++){ B[k]=Tb[k]; P[k]=Tpiv[k]; } n=nT;
      int r=0; for(int k=0;k<m;k++) if(((ES>>k)&1) && !((treeE>>k)&1)){ u128 cyc=path[eu[k]]^path[ev[k]]^((u128)1<<k); r+=insert(B,P,&n,cyc); }
      hist[s][r]++; count++;
      int cover = (ES == ((((u128)1)<<m)-1)) ? 1 : 0; full_cover[s]+=cover;
      if(r==13){ r13++; r13_cover+=cover; if(best_first[0]<0 && s==7){ for(int i=0;i<7;i++) best_first[i]=S[i]; } }
      if(cover && r!=13) cover_not13++;
      int i=s-1; while(i>=0 && S[i]==24-s+i) i--; if(i<0) break; S[i]++; for(int j=i+1;j<s;j++) S[j]=S[j-1]+1;
    }
    printf("%d:", s); for(int r=0;r<=13;r++) if(hist[s][r]) printf(" %d:%ld", r, hist[s][r]); printf("   (cubren todas las aristas: %ld)\n", full_cover[s]);
  }
  printf("coaliciones: %ld; con r=13: %ld, de ellas cubren todas las aristas: %ld; cubren todo pero r<13: %ld\n", count, r13, r13_cover, cover_not13);
  printf("primer testigo de tamaño 7 (orden lexicográfico): %d %d %d %d %d %d %d\n", best_first[0],best_first[1],best_first[2],best_first[3],best_first[4],best_first[5],best_first[6]);
  return 0; }
