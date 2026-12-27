#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TColor.h>
#include <vector>
#include <numeric>
#include <cstdio>
#include <stdexcept>

namespace hp {
using Wave = std::vector<double>;
constexpr int M=2500;
TTree* tree=nullptr;
double ts[2];
float wave[2][M];

void showRaw() {
    auto source=TFile::Open("HPGe_Co60_100MHz_4000.root");
    if(!source) throw std::runtime_error("ROOT file not found");
    tree=source->Get<TTree>("events");
    int N=tree->GetEntries();
    for(int j : {0,1}) {
        tree->SetBranchAddress(Form("ts%d",j),&ts[j]);
        tree->SetBranchAddress(Form("wave%d",j),wave[j]);
    }
    tree->GetEntry(0);
    printf("%d pairs    ts1 - ts0 = %.0f ns\n",N,ts[1]-ts[0]);

    auto c=new TCanvas("preamp","",1380,440);
    c->SetCanvasSize(1380,440);
    c->SetMargin(.09,.025,.16,.055);
    c->SetTicks(1,1);
    auto axes=c->DrawFrame(-5.05,-650,20.05,65);
    axes->SetXTitle("Time (#mus)");
    axes->SetYTitle("Preamp voltage (mV)");
    for(auto axis : {axes->GetXaxis(),axes->GetYaxis()}) {
        axis->SetLabelSize(.044);
        axis->SetTitleSize(.047);
    }
    axes->GetYaxis()->SetTitleOffset(.78);
    auto legend=new TLegend(.74,.60,.93,.83);
    for(int j : {0,1}) {
        auto g=new TGraph(M);
        for(int n=0;n<M;++n) {
            double t=(ts[j]-ts[0]+10*(n-500))/1000.;
            g->SetPoint(n,t,wave[j][n]);
        }
        legend->AddEntry(g,Form("HPGe %d",j),"l");
        g->SetLineColor(TColor::GetColor(j?"#C45010":"#1557A1"));
        g->SetLineWidth(2);
        g->Draw("L");
    }
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->Draw();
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
