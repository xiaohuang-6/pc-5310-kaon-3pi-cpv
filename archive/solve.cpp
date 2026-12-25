#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
constexpr double pi=M_PI;
double sq(double x){return x*x;}

int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]);bool test=argc>4;
 int n=test?8:8192;vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
  mt19937_64 gen(((uint64_t)id<<32)+((uint64_t)t<<24)+i);
  uniform_real_distribution<double> uni; normal_distribution<double> norm;
  auto U=[&](){return uni(gen);};auto G=[&](){return norm(gen);};
  ostringstream s;s<<setprecision(11)<<'[';int col=0;
  auto put=[&](double a){if(col++)s<<',';s<<a;};

 double d=.08+.34*U(),scale=1,x=1,b=.15*G(),a=.4*G(),off=0,sigma=.003*(1<<t);
 if(id==4010){x=.02;off=.004*G();a*=.05;b*=.05;}
 if(id==6580){x=50;d*=.5;a*=55;b*=50;sigma*=50;}
 if(id==212||id==2359){scale=.015+.3*U();off=x*pow(scale,3)*.5+(id==2359?.002*G():0);a*=scale;b*=scale;}
 if(id==190){scale=.01+.45*U();x=12;off=6*(1-pow(1+scale,-2))-scale*x;}
 if(id==4629){x=0;off=.005*G();a*=.2;b*=.2;sigma*=sqrt(2);}
 if(id==13916||id==5310)d*=.35;
 if(id==5310){x=.001;a*=.01;b*=.01;sigma*=.05;off=.0002*G();}
 double h=d*(.8+.4*U()),u[4],v[4],w[4],su=0,ss=0;
 for(int j=0;j<4;j++){double l=4+2*j;u[j]=exp(-h*l);su+=u[j];ss+=sq(u[j]);v[j]=scale*x+off+a*exp(-d*l)+b*exp(-2.4*d*l);w[j]=sigma*exp(.24*(l-4));}
 int R=test?200:32768;double p=0,r=0,p2=0,r2=0;
 for(int k=0;k<R;k++){double z=G(),f=0,y=0;
 for(int j=0;j<4;j++){y=(v[j]+w[j]*(.6*z+.8*G()))/scale;f+=y*(ss-su*u[j])/(4*ss-su*su);}
 p+=y-x;p2+=sq(y-x);r+=f-x;r2+=sq(f-x);}
 for(double y:{d,h,scale,off,x,p/R,r/R,sqrt(p2/R),sqrt(r2/R)})put(y);
  rows[i]=s.str()+"]";
 }
 ofstream f(argv[3]);f<<R"({"pc":)"<<id<<R"(,"task":)"<<t<<R"(,"columns":["gap","gap_assumed","source_scale","subtraction_offset","target","plateau_bias","fit_bias","plateau_rmse","fit_rmse"],"rows":[)";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}\n";
}
