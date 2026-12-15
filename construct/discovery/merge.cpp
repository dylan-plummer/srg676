#include<bits/stdc++.h>
using namespace std;
using I=array<int,13>;
using V=array<signed char,13>;
using U=uint64_t;
using S=pair<int,V>;
I C[26][13];
U code(int id,V r){
 U u=id;for(int x:r)u=5*u+x+2;return u;
}
int rev(U u,V&r){
 for(int i=12;i>=0;i--)r[i]=u%5-2,u/=5;
 return u;
}
template<class T>void out(T x){for(int i:x)cout<<i<<" ";cout<<endl;}
V tr(const V&x,const I*A){
 I y{};V v;
 for(int i=0;i<13;i++)if(x[i])for(int j=0;j<13;j++)y[j]+=x[i]*A[i][j];
 for(int j=0;j<13;j++)v[j]=y[j];return v;
}
int sm(const V&x){return accumulate(x.begin(),x.end(),0);}
U key(const V&f,int occ){
 V y;for(int i=0;i<13;i++)y[i]=f[i]/2+20+40*(occ>>i&1);
 sort(y.begin(),y.end());U u=0;for(int x:y)u=u*293+x;return u;
}
int allowed(int i,int sum,int k){
 if(sum==-6||sum==4)return !(i&1);
 else return sum==-1&&(i&1);
}
unordered_map<U,U> Z;
void zero(int i,int n,int s,V&r,int m){
 if(i==13){
   if(!(s==-6||s==4))return;
   for(int t=0;t<26;t++){
     auto f=tr(r,C[t]);Z.emplace(key(f,m),code(t,r));
   }return;
 }
 r[i]=0;zero(i+1,n,s,r,m);
 if(n<8)for(int e:{-2,2})r[i]=e,zero(i+1,n+1,s+e,r,m|1<<i);
}
struct A{
 int id;
 V u,F,r,p,sg;
};
struct Line{
 int k;
 I v[2],y[2];
 vector<A> R;
 unordered_multimap<U,int> D;
 long long ct[8]{};
 V w{},z{},q0{},q1{},q2{},f2{};
 const A*X,*Y;V perm;
 void end(int i,int sum,int su,int occ){
    if(i==13){
       ct[5]++;
       if(sum!=-1||su!=4)return;
       U h=key(f2,occ);
       if(!Z.count(h))return;
       cout<<"POTENTIAL "<<k<<endl;
       for(int a=0;a<2;a++){out(v[a]);out(y[a]);}
       for(auto*T:{X,Y}){cout<<T->id<<endl;out(T->sg);out(T->p);out(T->r);out(T->F);}
       out(perm);
       out(w);out(z);out(q0);out(q1);out(q2);out(f2);cout<<occ<<endl;
       V r;cout<<rev(Z.at(h),r)<<endl;out(r);
       exit(0);
    }
    int j=perm[i];
    int a=abs(y[0][i])+abs(X->r[i]),b=abs(y[1][i])+abs(Y->r[j]);
    int h0=abs(y[0][i])==1?1:2-a,h1=abs(y[1][i])==1?1:2-b;
    int is=(v[0][i]|v[1][i])&1;
    for(int c:{-1,1}){
       if(!h0&&c==1)continue;
       int q=h0*c,W=X->F[i]-5*q,s=(Y->F[j]-W)/5;
       if(abs(s)!=h1||abs(W)>14||((W/2+q+s)&1)==0)continue;
       w[i]=W;q0[i]=q;q1[i]=s;
       for(int l:{-1,1}){
          int f=l-W/2-q-s;
          if(abs(f)>(is?0:2)||f%2)continue;
          z[i]=l;q2[i]=f;f2[i]=W+5*f;
          end(i+1,sum+l,su+W,occ|int(!f&&!is)<<i);
       }
    }
 }
 void join(int i,int mask){
   if(!mask){
      ct[4]++;
      end(0,0,0,0);return;
   }
   int last=-1;
   for(int t=mask;t;t&=t-1){
      int j=__builtin_ctz(t);
      if(X->u[i]!=Y->u[j])break;
      int d=abs(Y->r[j])*100+Y->F[j];if(d==last)continue;last=d;
      perm[i]=j;join(i+1,mask^(1<<j));
   }
 }
 int group[13];int side;
 I *sortC;
 A cur;
 void add(){
   ct[side]++;
   auto&d=cur;
   auto t=tr(d.r,sortC);
   int rs=sm(d.r);
   A p=d;V ix{};
   for(int i=0;i<13;i++)ix[i]=i;
   for(int i=0;i<13;i++){
     int b=t[i];
     d.u[i]=group[i]*5+((b+50)%5);
   }
   sort(ix.begin(),ix.end(),[&](int a,int b){return d.u[a]<d.u[b];});
   U h=0;
   for(int i=0;i<13;i++){
     int z=ix[i];p.u[i]=d.u[z];p.F[i]=t[z];p.r[i]=d.r[z];p.p[i]=d.p[z];p.sg[i]=d.sg[z];
     h=5*h+p.u[i]%5;
   }
   if(side){
      D.emplace(h,R.size());R.push_back(p);return;
   }
   auto[a,b]=D.equal_range(h);
   X=&p;
   for(auto i=a;i!=b;i++){
      ct[2]++;
      Y=&R[i->second];
      if(rs+sm(Y->r)!=-7&&rs+sm(Y->r)!=3)continue;
      ct[3]++;join(0,8191);
   }
 }
 int target;
 void rec(int j,int sum){
    if(j==13){
       if(sum==-1||sum==-6||sum==4)add();
       return;
    }
    int a=abs(y[side][j]);
    if(a==2)cur.r[j]=0,rec(j+1,sum);
    else if(a==1)for(int e:{-1,1})cur.r[j]=e,rec(j+1,sum+e);
    else for(int e:{0,-2,2})cur.r[j]=e,rec(j+1,sum+e);
 }
 void maps(int j,int mask,const V&w,const V&sg){
   if(j==13){
      I A[13];for(int i=0;i<13;i++)for(int l=0;l<13;l++)A[i][l]=C[cur.id][cur.p[i]][cur.p[l]];
      sortC=A;rec(0,0);return;
   }
   for(int t=mask;t;t&=t-1){
      int i=__builtin_ctz(t);
      if(j&&group[j]==group[j-1]&&i<cur.p[j-1])continue;
      if(w[i]!=v[side][j])continue;
      cur.p[j]=i;cur.sg[j]=sg[i];maps(j+1,mask^(1<<i),w,sg);
   }
 }
 void begin(int t,int h,V&a){
   if(h==0){
      for(int i=0;i<(side?5-k:1);i++){
        V b=a;
        if(side){int z=i;for(auto&v:b)if(v&&z--==0){v=-1;break;}}
        for(int j=0;j<26;j++){
           V w=tr(b,C[j]);cur.id=j;
           maps(0,8191,w,b);
        }
      }
      return;
   }
   for(int j=t;j<=13-h;j++)a[j]=1,begin(j+1,h-1,a),a[j]=0;
 }
 void run(){
   for(int i=1;i<13;i++)group[i]=group[i-1]+(v[0][i]!=v[0][i-1]||v[1][i]!=v[1][i-1]);
   V a{};
   side=1;begin(0,5-k,a);
   cerr<<"Stored "<<D.size()<<endl;
   side=0;begin(0,k,a);
   for(auto x:ct)cerr<<x<<" ";cerr<<endl;
 }
};
int main(int argc,char**argv){
 ifstream c("../../data/catalogue.txt");if(!c){cerr<<"cannot open ../../data/catalogue.txt\n";return 1;}for(auto&a:C)for(auto&r:a)for(int&x:r)c>>x;
 V r{};zero(0,0,0,r,0);cerr<<"C "<<Z.size()<<endl;
 ifstream f("lines");if(!f){cerr<<"cannot open lines\n";return 1;}
 for(int j=0;j<1;j++){
    Line t;f>>t.k;
    for(int i=0;i<13;i++)f>>t.v[0][i]>>t.v[1][i]>>t.y[0][i]>>t.y[1][i];
    if(argc>1&&(j<atoi(argv[1])||j>=atoi(argv[2])))continue;
    cerr<<"Begin "<<j<<" "<<clock()/1e6<<endl;
    t.run();
 }
}
