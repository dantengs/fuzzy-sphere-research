#include "propagate.hpp"
#include <fstream>
#include <iomanip>
#include <string>

using Both=array<Ket,2>;
double max_state=0,max_logscale=0;
void compare(const Both &x) {
    Vec delta=x[0].x;
    axpy(delta,-1,x[1].x);
    max_state=max(max_state,norm2(delta));
    max_logscale=max(max_logscale,double(abs(x[0].logamp-x[1].logamp)));
    insist(max_state<=5e-11 && max_logscale<=5e-11,"normalized-state audit");
}

int main(int argc,char **argv) try {
    insist(argc==2,"usage: continuous N");
    int n=stoi(argv[1]);
    insist(n==4||n==5||n==8,"unregistered size");
    Sector scalar(n,0),raised(n,1);
    CSR h0(scalar,scalar,0,true),h1(raised,raised,0,true);
    vector<CSR> op;
    for (int k:{0,2,4}) if (k<n) op.emplace_back(scalar,scalar,k);
    const int count=int(op.size());
    op.emplace_back(raised,scalar,-1);
    array<Policy,2> p={{{4,1.e-14,11,false},{3,5.e-16,6,true}}};
    Both state={Ket{scalar.trial()},Ket{scalar.trial()}};
    int time=0;
    double subtraction=0;
    for (int L:{200,300}) {
        // Full projectors start at the same trial determinant. Reuse the prefix.
        int earliest=L/2-11;
        for (int a=0;a<2;a++) propagate(state[a],h0,earliest-time,p[a]);
        compare(state);
        array<Both,12> cuts;
        cuts[11]=move(state);
        for (int j=10;j>=0;j--) {
            cuts[j]=cuts[j+1];
            for (int a=0;a<2;a++) propagate(cuts[j][a],h0,1,p[a]);
            compare(cuts[j]);
        }
        array<ofstream,2> raw;
        double energy[2];
        for (int a=0;a<2;a++) {
            auto &mid=cuts[0][a].x;
            energy[a]=dot(mid,h0(mid));
            raw[a].exceptions(ios::badbit|ios::failbit);
            raw[a].open("raw"+to_string(L)+"_"+to_string(a)+".txt");
            raw[a]<<setprecision(17);
        }
        for (int j=0;j<=11;j++) {
            vector<Both> legs(count+1);
            for (int k=0;k<=count;k++) {
                for (int a=0;a<2;a++) {
                    auto &side=cuts[j][a];
                    auto &y=legs[k][a];
                    y={op[k](side.x),side.logamp};
                    y.normalize();
                    propagate(y,k==count?h1:h0,j,p[a]);
                    y.logamp-=cuts[0][a].logamp;
                }
                compare(legs[k]);
            }
            for (int a=0;a<2;a++) {
                auto &out=raw[a]; auto &mid=cuts[0][a].x;
                auto v=[&](int k)->Vec&{return legs[k][a].x;};
                for (int k=0;k<=count;k++)
                    mul(v(k),double(expl(legs[k][a].logamp)));
                Vec one(count),late(count),two;
                // Late operator is the adjoint leg. Real H and V_k are symmetric.
                for (int k=0;k<count;k++) out<<(one[k]=dot(mid,v(k)))<<' ';
                for (int k=0;k<count;k++) out<<(late[k]=dot(v(k),mid))<<' ';
                for (int k=0;k<count;k++) for (int l=0;l<count;l++) {
                    two.push_back(dot(v(k),v(l)));
                    out<<two.back()<<' ';
                }
                for (int k=0;k<count;k++) axpy(v(k),-one[k],mid);
                for (int k=0;k<count;k++) for (int l=0;l<count;l++) {
                    double c=dot(v(k),v(l));
                    subtraction=max(subtraction,abs(c-(two[k*count+l]-late[k]*one[l])));
                    out<<c<<' ';
                }
                out<<dot(v(count),v(count))<<' '<<energy[a]<<'\n';
            }
            insist(subtraction<=2e-10,"connected subtraction");
            cerr<<"done L "<<L<<" offset "<<j<<endl;
        }
        for (auto &file:raw) file.close();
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
