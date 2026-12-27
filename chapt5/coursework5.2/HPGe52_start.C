#include <TCanvas.h>
#include <TFile.h>
#include <TTree.h>
#include <vector>
#include <numeric>
#include <cstdio>

namespace hp {
using Wave = std::vector<double>;
constexpr int M=2500;
TTree* tree=nullptr;
double ts[2];
float wave[2][M];

void showRaw() {
    auto source=TFile::Open("HPGe_Co60_100MHz_4000.root");
    tree=source->Get<TTree>("events");
    printf("%lld pairs\n",tree->GetEntries());

    auto c=new TCanvas("preamp","",1100,370);
    c->Divide(2,1);
    c->cd(1);
    tree->Draw("wave0:Iteration$","","L",1);
    c->cd(2);
    tree->Draw("wave1:Iteration$","","L",1);
    c->Draw();
}
}

namespace hp {
struct Event {
    double ts[2];
    Wave v[2];
};
std::vector<Event> pulses;

void prepare() {
    int N=tree->GetEntries();
    pulses.resize(N);
    for(int j : {0,1}) {
        tree->SetBranchAddress(Form("ts%d",j),&ts[j]);
        tree->SetBranchAddress(Form("wave%d",j),wave[j]);
    }
    for(int i=0;i<N;++i) {
        tree->GetEntry(i);
        for(int j : {0,1}) {
            pulses[i].ts[j]=ts[j];
            auto& w=pulses[i].v[j];
            w.assign(wave[j],wave[j]+M);
            double baseline=std::accumulate(w.begin(),w.begin()+400,0.)/400;
            for(double& u : w) u=baseline-u;
        }
    }
}
}

namespace hp {
Wave fast(const Wave& v, int L=10, int G=10) {
    int h=2*L+G;
    Wave u(h,0.), F(v.size());
    u.insert(u.end(),v.begin(),v.end());
    double S=0.;
    for(int i=h;i<int(u.size());++i) {
        S+=u[i]-u[i-L]-u[i-L-G]+u[i-h];
        F[i-h]=S/L;
    }
    return F;
}
}

void HPGe52_start() {
    hp::showRaw();
    hp::prepare();
}
