// search.c - stream a TGLC bulk tar (already gunzipped) on stdin, run a box-least-squares
// transit search on selected stars, write one CSV row per star searched and dump the
// light curves of anything that looks interesting.
// usage: search out.csv out.lcs known_tics.txt Tmin Tmax Pmin Pmax snrdump nthreads
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <pthread.h>
#include <immintrin.h>

#define MAXN 4200
#define BLOCK 400
#define NBMAX 256

typedef struct {
  int64_t gaia, tic; double ra, dec; float T, G, BP, RP; int cam, ccd, n, known;
  double *t; float *fa, *fp; int16_t *q1, *q2;
} LC;

static float Tmin=13.3, Tmax=15.4; static double Pmin=0.3, Pmax=2.2, snrdump=8.0, Pmin2=0, Pmax2=0; static FILE *fout2=NULL;
static int64_t *known; static int nknown;
static FILE *fout, *flc;
static pthread_mutex_t mout=PTHREAD_MUTEX_INITIALIZER, mq=PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t cq=PTHREAD_COND_INITIALIZER, cs=PTHREAD_COND_INITIALIZER;
typedef struct { LC *lc; int n; } Blk;
#define QMAX 6
static Blk queue[QMAX]; static int qh=0, qn=0, done=0;
static long nfiles=0, nsel=0, nsearched=0, ndumped=0;

static int cmpf(const void*a,const void*b){float x=*(float*)a,y=*(float*)b;return (x>y)-(x<y);}
static int cmpll(const void*a,const void*b){int64_t x=*(int64_t*)a,y=*(int64_t*)b;return (x>y)-(x<y);}
static float medianf(float *a,int n){ // quickselect, destroys order
  if(n<=0) return NAN; int k=n/2,l=0,r=n-1;
  while(l<r){ float p=a[(l+r)/2]; int i=l,j=r; while(i<=j){ while(a[i]<p)i++; while(a[j]>p)j--; if(i<=j){float t=a[i];a[i]=a[j];a[j]=t;i++;j--;} }
    if(k<=j) r=j; else if(k>=i) l=i; else break; }
  return a[k];
}
static uint32_t be32(const unsigned char*p){return ((uint32_t)p[0]<<24)|(p[1]<<16)|(p[2]<<8)|p[3];}
static float bef(const unsigned char*p){uint32_t u=be32(p);float f;memcpy(&f,&u,4);return f;}
static double bed(const unsigned char*p){uint64_t u=((uint64_t)be32(p)<<32)|be32(p+4);double d;memcpy(&d,&u,8);return d;}
static int16_t bei16(const unsigned char*p){return (int16_t)((p[0]<<8)|p[1]);}

static int card(const unsigned char*h,int len,const char*key,char*val){ // returns 1 if found
  char k[9]; snprintf(k,9,"%-8s",key);
  for(int i=0;i+80<=len;i+=80){ if(!memcmp(h+i,k,8)&&h[i+8]=='='){ memcpy(val,h+i+10,70); val[70]=0; char*c=strchr(val,'/'); if(c)*c=0; return 1;} if(!memcmp(h+i,"END     ",8)) return 0; }
  return 0;
}
static double cardd(const unsigned char*h,int len,const char*key){char v[80]; if(!card(h,len,key,v)) return NAN; char*e; double d=strtod(v,&e); return e==v?NAN:d;}
static int hdrlen(const unsigned char*h,long max){ for(long i=0;i+80<=max;i+=80) if(!memcmp(h+i,"END     ",8)) return (int)((i/2880+1)*2880); return -1; }

typedef struct { double P,t0,depth,edepth,dur,snr,sde; } Res;

// weighted BLS for dips. t (days, relative), y, w (inverse variance)
static void bls(const float*t,const float*y,const float*w,int n,double Tb,double pmin,double pmax,Res*R){
  static __thread float *sp=NULL; static __thread int spn=0;
  if(!sp){spn=60000; sp=malloc(sizeof(float)*spn);}
  double W=0,m=0; for(int i=0;i<n;i++){W+=w[i];m+=w[i]*y[i];} m/=W;
  static __thread float wy[MAXN] __attribute__((aligned(32))), wn[MAXN] __attribute__((aligned(32)));
  float iW=(float)(1.0/W); for(int i=0;i<n;i++){ wn[i]=w[i]*iW; wy[i]=wn[i]*(float)(y[i]-m);} // sum(wn)=1
  double f=1.0/pmax,fm=1.0/pmin; int k=0; float best=0; double fbest=0; int nbest=0;
  static __thread int bin[MAXN] __attribute__((aligned(32)));
  int n4=n/4; static __thread float wyw[2*MAXN] __attribute__((aligned(32))); for(int i=0;i<n;i++){wyw[2*i]=wy[i];wyw[2*i+1]=wn[i];} const __m128 z0=_mm_setzero_ps();
  while(f<fm && k<spn){
    double q=0.075*cbrt(f*f); if(q>0.2)q=0.2;
    int nb=(int)(4.0/q+0.5); if(nb>NBMAX-40) nb=NBMAX-40; if(nb<16) nb=16;
    float H[4][NBMAX+16][2]; for(int a=0;a<4;a++) memset(H[a],0,sizeof(float)*2*(nb+1)); float ff=(float)f, fn=(float)nb;
    for(int i=0;i<n;i++){ float ph=t[i]*ff; ph-=(float)(int)ph; bin[i]=(int)(ph*fn); }
    for(int i=0;i<n4;i++){ int i1=i+n4,i2=i1+n4,i3=i2+n4;
      #define AD(a,j) { __m64*p=(__m64*)H[a][bin[j]]; _mm_storel_pi(p,_mm_add_ps(_mm_loadl_pi(z0,p),_mm_loadl_pi(z0,(const __m64*)(wyw+2*(j))))); }
      AD(0,i) AD(1,i1) AD(2,i2) AD(3,i3) }
    for(int i=4*n4;i<n;i++){ H[0][bin[i]][0]+=wy[i]; H[0][bin[i]][1]+=wn[i]; }
    float S[NBMAX+24] __attribute__((aligned(32))),Wb[NBMAX+24] __attribute__((aligned(32)));
    for(int b=0;b<nb;b++){ S[b]=H[0][b][0]+H[1][b][0]+H[2][b][0]+H[3][b][0]; Wb[b]=H[0][b][1]+H[1][b][1]+H[2][b][1]+H[3][b][1]; }
    for(int b=0;b<16;b++){ S[nb+b]=S[b]; Wb[nb+b]=Wb[b]; }
    float s1[NBMAX] __attribute__((aligned(32))),r1[NBMAX] __attribute__((aligned(32))); for(int b=0;b<nb;b++){s1[b]=S[b];r1[b]=Wb[b];}
    float pk=0;
    for(int d=2;d<=8;d++){ float mx=0; const float*Sp=S+d-1,*Wp=Wb+d-1; for(int b=0;b<nb;b++){ float s=s1[b]+Sp[b],r=r1[b]+Wp[b]; s1[b]=s;r1[b]=r; float sn=s<0?s:0; float c=sn*sn/(r*(1.0f-r)+1e-9f); mx=mx>c?mx:c; } if(mx>pk) pk=mx; }
    sp[k]=pk; if(pk>best){best=pk; fbest=f; nbest=nb;}
    f+=q/(2.2*Tb); k++;
  }
  double a=0,b2=0; for(int i=0;i<k;i++){ sp[i]=sqrtf(sp[i]*(float)W); a+=sp[i]; } a/=k; for(int i=0;i<k;i++) b2+=(sp[i]-a)*(sp[i]-a); b2=sqrt(b2/k);
  double bst=sqrt(best*W); R->snr=bst; R->sde=(bst-a)/b2; R->P=fbest>0?1/fbest:1; R->t0=0; R->dur=0.1;
  if(fbest>0){ int nb=nbest; double S[NBMAX+24]={0},Wb[NBMAX+24]={0}; for(int i=0;i<n;i++){ double ph=t[i]*fbest; ph-=floor(ph); int b=(int)(ph*nb); if(b>=nb)b=nb-1; S[b]+=wy[i]; Wb[b]+=wn[i]; } for(int b=0;b<16;b++){S[nb+b]=S[b];Wb[nb+b]=Wb[b];}
    double pk=0; for(int b=0;b<nb;b++){ double s=S[b],r=Wb[b]; for(int d=2;d<=8;d++){ s+=S[b+d-1]; r+=Wb[b+d-1]; if(s<0){ double c=s*s/(r*(1-r)+1e-9); if(c>pk){pk=c; R->t0=(b+d*0.5)/nb/fbest; R->dur=d/(double)nb/fbest;} } } } }
}
// box statistic at given ephemeris: returns depth, error, n in transit
static void box(const float*t,const float*y,const float*w,int n,double P,double t0,double dur,double*dep,double*ed,int*nin){
  double s=0,ws=0,so=0,wo=0; int c=0;
  for(int i=0;i<n;i++){ double x=(t[i]-t0)/P; x-=floor(x+0.5); x*=P; if(fabs(x)<dur/2){s+=w[i]*y[i];ws+=w[i];c++;} else if(fabs(x)<dur*2.5){so+=w[i]*y[i];wo+=w[i];} }
  *nin=c; if(ws>0&&wo>0){*dep=so/wo-s/ws; *ed=sqrt(1/ws+1/wo);} else {*dep=NAN;*ed=NAN;}
}
static void refine(const float*t,const float*y,const float*w,int n,double Tb,Res*R){
  double W=0,m=0; for(int i=0;i<n;i++){W+=w[i];m+=w[i]*y[i];} m/=W;
  double bP=R->P,bt=R->t0,bd=R->dur,bc=0;
  double q=R->dur/R->P, df=q/(3.0*Tb);
  const int NB=200;
  for(int j=-12;j<=12;j++){ double f=1/R->P+j*df/8.0; double S[NB+80],Wb[NB+80]; memset(S,0,sizeof S); memset(Wb,0,sizeof Wb);
    for(int i=0;i<n;i++){ double ph=t[i]*f; ph-=floor(ph); int b=(int)(ph*NB); if(b>=NB)b=NB-1; S[b]+=w[i]*(y[i]-m); Wb[b]+=w[i]; }
    for(int b=0;b<80;b++){S[NB+b]=S[b];Wb[NB+b]=Wb[b];}
    int dmin=(int)(q*NB*0.5); if(dmin<4)dmin=4; int dmax=(int)(q*NB*1.6)+2; if(dmax>78)dmax=78;
    for(int b=0;b<NB;b++){ double s=0,r=0; for(int d=1;d<=dmax;d++){ s+=S[b+d-1]; r+=Wb[b+d-1]; if(d>=dmin&&s<0&&r>0){ double c=s*s/(r*(1-r/W)); if(c>bc){bc=c;bP=1/f;bt=(b+d*0.5)/NB/f;bd=d/(double)NB/f;} } } }
  }
  if(bc>0){R->P=bP;R->t0=bt;R->dur=bd;R->snr=sqrt(bc);}
}
static void refineL(const float*t,const float*y,const float*w,int n,double Tb,Res*R){
  double W=0,m=0; for(int i=0;i<n;i++){W+=w[i];m+=w[i]*y[i];} m/=W;
  double bP=R->P,bt=R->t0,bd=R->dur,bc=0;
  double q=R->dur/R->P, df=q/(3.0*Tb);
  const int NB=1000;
  for(int j=-12;j<=12;j++){ double f=1/R->P+j*df/8.0; double S[NB+160],Wb[NB+160]; memset(S,0,sizeof S); memset(Wb,0,sizeof Wb);
    for(int i=0;i<n;i++){ double ph=t[i]*f; ph-=floor(ph); int b=(int)(ph*NB); if(b>=NB)b=NB-1; S[b]+=w[i]*(y[i]-m); Wb[b]+=w[i]; }
    for(int b=0;b<160;b++){S[NB+b]=S[b];Wb[NB+b]=Wb[b];}
    int dmin=(int)(q*NB*0.5); if(dmin<4)dmin=4; int dmax=(int)(q*NB*1.6)+2; if(dmax>158)dmax=158;
    for(int b=0;b<NB;b++){ double s=0,r=0; for(int d=1;d<=dmax;d++){ s+=S[b+d-1]; r+=Wb[b+d-1]; if(d>=dmin&&s<0&&r>0){ double c=s*s/(r*(1-r/W)); if(c>bc){bc=c;bP=1/f;bt=(b+d*0.5)/NB/f;bd=d/(double)NB/f;} } } }
  }
  if(bc>0){R->P=bP;R->t0=bt;R->dur=bd;R->snr=sqrt(bc);}
}


// average fine-cadence points into ~30 min bins (used only for the first BLS pass)
static int rebin(const float*t,const float*y,const float*w,int n,float*tb,float*yb,float*wb){
  int m=0; for(int i=0;i<n;){ double a=0,b=0,c=0; float t0=t[i]; while(i<n&&t[i]-t0<0.0201f){ a+=w[i]*(double)(t[i]-t0); b+=w[i]*(double)y[i]; c+=w[i]; i++; } tb[m]=t0+(float)(a/c); yb[m]=(float)(b/c); wb[m]=(float)c; m++; } return m; }
static void process(Blk b){
  // per-cadence noise profile from this block of stars, keyed by row index (same cadences for one ccd)
  int nmax=0; for(int i=0;i<b.n;i++) if(b.lc[i].n>nmax) nmax=b.lc[i].n;
  float *prof=malloc(sizeof(float)*nmax), *off=malloc(sizeof(float)*nmax);
  float **yy=malloc(sizeof(float*)*b.n); float *sig=malloc(sizeof(float)*b.n); int *usep=malloc(sizeof(int)*b.n); float *sigo=malloc(sizeof(float)*b.n);
  float tmp[MAXN];
  for(int i=0;i<b.n;i++){ LC*L=&b.lc[i]; float s[2]={NAN,NAN};
    for(int k=0;k<2;k++){ float*f=k?L->fp:L->fa; int c=0; for(int j=1;j<L->n;j++) if(isfinite(f[j])&&isfinite(f[j-1])&&!L->q1[j]&&!L->q2[j]&&!L->q1[j-1]&&!L->q2[j-1]) tmp[c++]=fabsf(f[j]-f[j-1]); if(c>200) s[k]=1.4826f*medianf(tmp,c)/1.41421f; }
    usep[i]= (isfinite(s[1]) && (!isfinite(s[0])||s[1]<s[0])); sig[i]=usep[i]?s[1]:s[0]; sigo[i]=usep[i]?s[0]:s[1];
    yy[i]=usep[i]?L->fp:L->fa;
  }
  for(int j=0;j<nmax;j++){ int c=0; for(int i=0;i<b.n;i++) if(j<b.lc[i].n&&isfinite(yy[i][j])&&sig[i]>0&&!b.lc[i].q1[j]&&!b.lc[i].q2[j]) tmp[c++]=(yy[i][j]-1.0f)/sig[i];
    if(c<20){prof[j]=NAN;off[j]=0;continue;} float m=medianf(tmp,c); for(int i=0;i<c;i++) tmp[i]=fabsf(tmp[i]-m); prof[j]=1.4826f*medianf(tmp,c); off[j]=m; }
  { int c=0; for(int j=0;j<nmax;j++) if(isfinite(prof[j])) tmp[c++]=prof[j]; float m=c?medianf(tmp,c):1; for(int j=0;j<nmax;j++) prof[j]/=m; }
  float *t=malloc(sizeof(float)*MAXN),*y=malloc(sizeof(float)*MAXN),*w=malloc(sizeof(float)*MAXN),*y2=malloc(sizeof(float)*MAXN);
  for(int i=0;i<b.n;i++){ LC*L=&b.lc[i]; if(!(sig[i]>0)) goto fre;
    { double tref=NAN; int n=0; float*alt=usep[i]?L->fa:L->fp; float s0=sig[i];
      for(int j=0;j<L->n;j++){ if(!isfinite(yy[i][j])||!isfinite(L->t[j])||L->q1[j]||L->q2[j]||!isfinite(prof[j])||prof[j]>2.0f) continue;
        float v=yy[i][j]-1.0f-off[j]*s0*0.0f; if(v>4.0f*s0*prof[j]||v<-(5.0f*s0*prof[j]+0.05f)) continue;
        if(isnan(tref)) tref=L->t[j]; float p=prof[j]<0.8f?0.8f:prof[j]; t[n]=(float)(L->t[j]-tref); y[n]=v; y2[n]=isfinite(alt[j])?alt[j]-1.0f:NAN; w[n]=1.0f/(s0*s0*p*p); n++; if(n>=MAXN) break; }
      if(n<400) goto fre;
      double Tb=t[n-1]; memcpy(tmp,y,sizeof(float)*n); float md=medianf(tmp,n); for(int j=0;j<n;j++) tmp[j]=fabsf(y[j]-md); float mad=1.4826f*medianf(tmp,n);
      __sync_fetch_and_add(&nsearched,1);
      for(int pass=0;pass<(fout2?2:1);pass++){ double p0_=pass?Pmin2:Pmin,p1_=pass?Pmax2:Pmax; FILE*fo=pass?fout2:fout;
      Res R; { int cf=0; for(int j=1;j<n;j++) if(t[j]-t[j-1]<0.0125f) cf++; if(cf>n/2){ static __thread float tb[MAXN],yb[MAXN],wb[MAXN]; int m=rebin(t,y,w,n,tb,yb,wb); bls(tb,yb,wb,m,Tb,p0_,p1_,&R); } else bls(t,y,w,n,Tb,p0_,p1_,&R); } if(R.snr<(pass?7.0:6.0)&&!L->known) continue; if(pass) refineL(t,y,w,n,Tb,&R); else refine(t,y,w,n,Tb,&R);
      double d,ed; int nin; box(t,y,w,n,R.P,R.t0,R.dur,&d,&ed,&nin);
      double d1,e1,d2,e2,ds,es; int n1,n2,ns; box(t,y,w,n,2*R.P,R.t0,R.dur,&d1,&e1,&n1); box(t,y,w,n,2*R.P,R.t0+R.P,R.dur,&d2,&e2,&n2); box(t,y,w,n,R.P,R.t0+R.P/2,R.dur,&ds,&es,&ns);
      // depth in the other photometry
      double s=0,ws=0,so=0,wo=0; for(int j=0;j<n;j++) if(isfinite(y2[j])){ double x=(t[j]-R.t0)/R.P; x-=floor(x+0.5); x*=R.P; if(fabs(x)<R.dur/2){s+=w[j]*y2[j];ws+=w[j];} else if(fabs(x)<R.dur*2.5){so+=w[j]*y2[j];wo+=w[j];} }
      double dalt=(ws>0&&wo>0)?so/wo-s/ws:NAN;
      // first two harmonics out of transit (ellipsoidal etc)
      double A[5][6]; memset(A,0,sizeof A); for(int j=0;j<n;j++){ double x=(t[j]-R.t0)/R.P; x-=floor(x+0.5); if(fabs(x*R.P)<R.dur*0.6) continue; double ph=2*M_PI*x; double v[5]={1,cos(ph),sin(ph),cos(2*ph),sin(2*ph)}; for(int a=0;a<5;a++){ for(int c=0;c<5;c++) A[a][c]+=w[j]*v[a]*v[c]; A[a][5]+=w[j]*v[a]*y[j]; } }
      for(int a=0;a<5;a++){ double p=A[a][a]; if(fabs(p)<1e-12) p=1e-12; for(int c=a;c<6;c++) A[a][c]/=p; for(int r=0;r<5;r++) if(r!=a){ double g=A[r][a]; for(int c=a;c<6;c++) A[r][c]-=g*A[a][c]; } }
      // number of distinct transits and largest single-transit share
      int ntr=0; double tot=0,mx=0; int kmax=(int)(Tb/R.P)+2; double *st=calloc(kmax+2,sizeof(double)); for(int j=0;j<n;j++){ double x=(t[j]-R.t0)/R.P; double kk=floor(x+0.5); x=(x-kk)*R.P; int ik=(int)kk+1; if(fabs(x)<R.dur/2&&ik>=0&&ik<kmax+2) st[ik]+=-w[j]*y[j]; } for(int k=0;k<kmax+2;k++) if(st[k]!=0){ntr++; tot+=st[k]; if(st[k]>mx) mx=st[k];} free(st);
      pthread_mutex_lock(&mout);
      if(R.snr>=6.0||L->known) fprintf(fo,"%lld,%lld,%.6f,%.6f,%.3f,%.3f,%.3f,%.3f,%d,%d,%d,%d,%d,%.5f,%.5f,%.5f,%.6f,%.6f,%.5f,%.4f,%.2f,%.2f,%.6f,%.6f,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%.3f\n",(long long)L->gaia,(long long)L->tic,L->ra,L->dec,L->T,L->G,L->BP,L->RP,L->cam,L->ccd,L->known,usep[i],n,sig[i],sigo[i],mad,R.P,tref+R.t0,R.dur,R.dur*24,R.snr,R.sde,d,ed,nin,d1,e1,d2,e2,ds,es,dalt,A[1][5],A[2][5],A[3][5],A[4][5],ntr,tot>0?mx/tot:NAN);
      if(!pass&&((R.snr>=snrdump&&d<0.06)||L->known)){ ndumped++; int32_t hdr[2]={L->n,usep[i]}; fwrite(&L->gaia,8,1,flc); fwrite(&L->tic,8,1,flc); fwrite(hdr,4,2,flc); fwrite(L->t,8,L->n,flc); fwrite(L->fa,4,L->n,flc); fwrite(L->fp,4,L->n,flc); fwrite(L->q1,2,L->n,flc); fwrite(L->q2,2,L->n,flc); fwrite(prof,4,L->n,flc); }
      pthread_mutex_unlock(&mout);
      }
    }
    fre: ;
  }
  for(int i=0;i<b.n;i++){ LC*L=&b.lc[i]; free(L->t);free(L->fa);free(L->fp);free(L->q1);free(L->q2);}
  free(b.lc);free(prof);free(off);free(yy);free(sig);free(sigo);free(usep);free(t);free(y);free(w);free(y2);
}
static void*worker(void*a){ for(;;){ pthread_mutex_lock(&mq); while(qn==0&&!done) pthread_cond_wait(&cq,&mq); if(qn==0&&done){pthread_mutex_unlock(&mq);return NULL;} Blk b=queue[qh]; qh=(qh+1)%QMAX; qn--; pthread_cond_signal(&cs); pthread_mutex_unlock(&mq); process(b);} }
static void push(Blk b){ pthread_mutex_lock(&mq); while(qn==QMAX) pthread_cond_wait(&cs,&mq); queue[(qh+qn)%QMAX]=b; qn++; pthread_cond_signal(&cq); pthread_mutex_unlock(&mq); }
static int readn(unsigned char*b,size_t n){ size_t g=0; while(g<n){ size_t r=fread(b+g,1,n-g,stdin); if(r==0) return 0; g+=r;} return 1; }
static int skipn(size_t n){ static unsigned char s[1<<16]; while(n){ size_t k=n>sizeof s?sizeof s:n; if(!readn(s,k)) return 0; n-=k;} return 1; }

int main(int c,char**v){
  if(c<10){fprintf(stderr,"usage\n");return 1;}
  fout=fopen(v[1],"w"); flc=fopen(v[2],"wb"); Tmin=atof(v[4]);Tmax=atof(v[5]);Pmin=atof(v[6]);Pmax=atof(v[7]);snrdump=atof(v[8]); int nt=atoi(v[9]); if(c>12){ fout2=fopen(v[10],"w"); Pmin2=atof(v[11]); Pmax2=atof(v[12]); }
  FILE*fk=fopen(v[3],"r"); known=malloc(8*200000); long long x; while(fk&&fscanf(fk,"%lld",&x)==1&&nknown<200000) known[nknown++]=x; if(fk)fclose(fk); qsort(known,nknown,8,cmpll);
  setvbuf(stdin,NULL,_IOFBF,1<<20);
  fprintf(fout,"gaia,tic,ra,dec,T,G,BP,RP,cam,ccd,known,usepsf,n,sig,sigalt,mad,P,t0,dur,durh,snr,sde,depth,edepth,nin,dodd,eodd,deven,eeven,dsec,esec,dalt,c1,s1,c2,s2,ntr,maxfrac\n");
  if(fout2) fprintf(fout2,"gaia,tic,ra,dec,T,G,BP,RP,cam,ccd,known,usepsf,n,sig,sigalt,mad,P,t0,dur,durh,snr,sde,depth,edepth,nin,dodd,eodd,deven,eeven,dsec,esec,dalt,c1,s1,c2,s2,ntr,maxfrac\n");
  pthread_t th[64]; for(int i=0;i<nt;i++) pthread_create(&th[i],NULL,worker,NULL);
  unsigned char h[512]; unsigned char*buf=malloc(1<<22); LC*blk=malloc(sizeof(LC)*BLOCK); int nb=0,curccd=-1;
  while(readn(h,512)){
    if(h[0]==0) continue; char sz[13]; memcpy(sz,h+124,12); sz[12]=0; size_t size; if((unsigned char)h[124]&0x80){size=0; for(int i=4;i<12;i++) size=(size<<8)|h[124+i];} else size=strtoull(sz,NULL,8);
    size_t pad=(size+511)/512*512; char ty=h[156];
    if((ty!='0'&&ty!=0)||size<20000||size>(1<<22)-512){ if(!skipn(pad)) break; continue; }
    if(!readn(buf,pad)) break; nfiles++;
    int h0=hdrlen(buf,size); if(h0<0) continue; double T=cardd(buf,h0,"TESSMAG"),BP=cardd(buf,h0,"GAIA_BP"),RP=cardd(buf,h0,"GAIA_RP");
    char val[80]; int64_t tic=0,gaia=0; if(card(buf,h0,"TICID",val)){ char*p=strchr(val,'\''); tic=strtoll(p?p+1:val,NULL,10);} if(card(buf,h0,"GAIADR3",val)) gaia=strtoll(val,NULL,10);
    int kn=bsearch(&tic,known,nknown,8,cmpll)!=NULL;
    double col=BP-RP; int ok=(T>=Tmin&&T<=Tmax&&col>0.35&&col<2.6);
    if(!ok&&!kn) continue;
    // extension
    long naxis=0; { char q[80]; if(card(buf,h0,"NAXIS",q)) naxis=strtol(q,NULL,10); } long off=h0; if(naxis>0){ long sz1=labs((long)cardd(buf,h0,"BITPIX"))/8; for(int k=1;k<=naxis;k++){ char kk[9]; snprintf(kk,9,"NAXIS%d",k); sz1*=(long)cardd(buf,h0,kk);} off+=(sz1+2879)/2880*2880; }
    if(off+2880>(long)size) continue; int h1=hdrlen(buf+off,size-off); if(h1<0) continue; long rb=(long)cardd(buf+off,h1,"NAXIS1"),nr=(long)cardd(buf+off,h1,"NAXIS2"); if(rb!=36||nr<300||nr>MAXN||off+h1+rb*nr>(long)size) continue;
    LC L; L.gaia=gaia;L.tic=tic;L.known=kn;L.T=T;L.BP=BP;L.RP=RP;L.G=cardd(buf,h0,"GAIA_G");L.ra=cardd(buf,h0,"RA_OBJ");L.dec=cardd(buf,h0,"DEC_OBJ");L.cam=(int)cardd(buf,h0,"CAMERA");L.ccd=(int)cardd(buf,h0,"CCD");L.n=nr;
    L.t=malloc(8*nr);L.fa=malloc(4*nr);L.fp=malloc(4*nr);L.q1=malloc(2*nr);L.q2=malloc(2*nr);
    unsigned char*d=buf+off+h1; for(long i=0;i<nr;i++,d+=36){ L.t[i]=bed(d); L.fp[i]=bef(d+16); L.fa[i]=bef(d+20); L.q1[i]=bei16(d+32); L.q2[i]=bei16(d+34); }
    if(nb>0&&(curccd!=L.cam*10+L.ccd||nb==BLOCK)){ Blk b={blk,nb}; push(b); blk=malloc(sizeof(LC)*BLOCK); nb=0; }
    curccd=L.cam*10+L.ccd; blk[nb++]=L; nsel++;
  }
  if(nb){ Blk b={blk,nb}; push(b);} pthread_mutex_lock(&mq); done=1; pthread_cond_broadcast(&cq); pthread_mutex_unlock(&mq); for(int i=0;i<nt;i++) pthread_join(th[i],NULL);
  fclose(fout);fclose(flc); if(fout2) fclose(fout2); fprintf(stderr,"files %ld selected %ld searched %ld dumped %ld\n",nfiles,nsel,nsearched,ndumped); return 0;
}
