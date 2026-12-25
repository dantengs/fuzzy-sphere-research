#include "propagate.hpp"
#include <fstream>
#include <iomanip>
#include <string>

// Export what interactions() actually gives the V_k constructor: both
// flavours and all m's. The frontend Hahn audit runs before propagation.
void export_weights(int n) {
    ofstream out;
    out.exceptions(ios::badbit|ios::failbit);
    out.open("weights.txt");
    out<<setprecision(17);
    for (int k=0;k<n;k+=2) {
        auto channels=interactions(n,k,false);
        int ell=n-1-k;
        insist(int(channels.size())==2*ell+1,"channel count");
        for (int m=ell;m>=-ell;m--) for (auto t:channels[ell-m]) {
            int i=__builtin_ctzll(t.i), j=__builtin_ctzll(t.j);
            int a=(i%(2*n))/2, b=(j%(2*n))/2;
            insist(i<2*n && j>=2*n && i%2+j%2==1 && a+b==m+n-1,"flavours or m");
            out<<k<<" "<<m+n-1<<" "<<i%2<<" "<<a<<" "<<b<<" "<<t.w<<"\n";
        }
    }
    out.close();
}

using Both=array<Ket,2>;
using Files=array<ofstream,2>;
using Schemes=array<Policy,2>;
double max_state=0,max_logscale=0,subtraction=0;
void compare(const Both &x) {
    Vec delta=x[0].x;
    axpy(delta,-1,x[1].x);
    max_state=max(max_state,norm2(delta));
    max_logscale=max(max_logscale,double(abs(x[0].logamp-x[1].logamp)));
    insist(max_state<=5e-11 && max_logscale<=5e-11,"normalized-state audit");
}
void advance_both(Both &x,const CSR &h,int ticks,Schemes &p) {
    for (int a=0;a<2;a++) propagate(x[a],h,ticks,p[a]);
    compare(x);
}

// Let side be the state at either insertion, mid its uninserted propagation.
// The ratio to ||mid|| is applied after propagating each inserted leg.
void measure(const Both &side,const Both &mid,const CSR &h,const vector<CSR> &op,
             int j,Schemes &p,Files &raw) {
    int c=int(op.size());
    vector<Both> legs(c);
    for (int k=0;k<c;k++) {
        for (int a=0;a<2;a++) {
            auto &y=legs[k][a];
            y={op[k](side[a].x),side[a].logamp};
            y.normalize();
            propagate(y,h,j,p[a]);
            y.logamp-=mid[a].logamp;
        }
        compare(legs[k]);
    }
    for (int a=0;a<2;a++) {
        auto &out=raw[a]; auto &u=mid[a].x;
        auto v=[&](int k)->Vec&{return legs[k][a].x;};
        for (int k=0;k<c;k++) mul(v(k),double(expl(legs[k][a].logamp)));
        Vec one(c),late(c),two;
        for (int k=0;k<c;k++) out<<(one[k]=dot(u,v(k)))<<' ';
        for (int k=0;k<c;k++) out<<(late[k]=dot(v(k),u))<<' ';
        for (int k=0;k<c;k++) for (int l=0;l<c;l++) {
            two.push_back(dot(v(k),v(l)));
            out<<two.back()<<' ';
        }
        for (int k=0;k<c;k++) axpy(v(k),-one[k],u);
        for (int k=0;k<c;k++) for (int l=0;l<c;l++) {
            double x=dot(v(k),v(l));
            subtraction=max(subtraction,abs(x-(two[k*c+l]-late[k]*one[l])));
            out<<x<<' ';
        }
        out<<"\n";
    }
    insist(subtraction<=2e-10,"connected subtraction");
}

int main(int argc,char **argv) try {
    insist(argc==3,"usage: pairs N weights|run");
    int n=stoi(argv[1]);
    insist(n==5||n==8,"unregistered size");
    if (string(argv[2])=="weights") { export_weights(n); return 0; }
    insist(string(argv[2])=="run","unknown operation");
    Sector scalar(n,0);
    CSR h(scalar,scalar,0,true);
    vector<CSR> op;
    for (int k=0;k<n;k+=2) op.emplace_back(scalar,scalar,k);
    Schemes p={{{4,1.e-14,11,false},{3,5.e-16,6,true}}};
    Both state={Ket{scalar.trial()},Ket{scalar.trial()}};
    int time=0;
    for (int L:{200,300}) {
        int earliest=L/2-11;
        advance_both(state,h,earliest-time,p);
        array<Both,12> cuts;
        cuts[11]=move(state);
        for (int j=10;j>=0;j--) {
            cuts[j]=cuts[j+1];
            advance_both(cuts[j],h,1,p);
        }
        for (bool fixed:{false,true}) {
            string mode=fixed?"fixed":"mirror";
            Files raw;
            for (int a=0;a<2;a++) {
                raw[a].exceptions(ios::badbit|ios::failbit);
                raw[a].open(mode+to_string(L)+"_"+to_string(a)+".txt");
                raw[a]<<setprecision(17);
            }
            for (int j=0;j<=11;j++) {
                if (fixed) {
                    // Outer legs P=L*.04/2 are fixed. The *total* length
                    // increases by .08*j. Recompute the denominator at each j.
                    Both mid=cuts[0];
                    advance_both(mid,h,j,p);
                    measure(cuts[0],mid,h,op,j,p,raw);
                } else {
                    // Fixed total length. The outer legs each lose .04*j.
                    measure(cuts[j],cuts[0],h,op,j,p,raw);
                }
                cerr<<"done "<<mode<<" L "<<L<<" offset "<<j<<endl;
            }
            for (auto &file:raw) file.close();
        }
        time=L/2; state=move(cuts[0]);
    }
    cerr<<setprecision(12)<<"state_error "<<max_state<<" log_norm_error "<<max_logscale
        <<" conn_error "<<subtraction<<endl;
    for (auto &policy:p) {
        auto &s=policy.stats;
        cerr<<"segments "<<s.actions<<" products "<<s.mv<<" max_degree "<<s.worst_m
            <<" max_truncation_indicator "<<s.worst_rel<<endl;
    }
    return 0;
} catch(const exception &e) { cerr<<"failure "<<e.what()<<endl; return 1; }
