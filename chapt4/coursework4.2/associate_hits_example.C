#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <cmath>
#include <iostream>
#include <vector>

struct Hit {
    Long64_t ts;       // ns
    Double_t energy;   // keV
};

void associate_hits_example(const char *filename = "co60_hits.root") {
    TFile *f = TFile::Open(filename, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Cannot open input file" << std::endl;
        return;
    }
    TTree *tree = (TTree*)f->Get("tree");
    if (!tree) {
        std::cerr << "Cannot find tree" << std::endl;
        f->Close();
        return;
    }
    Double_t ge;
    Int_t gid;
    Long64_t gts;
    tree->SetBranchAddress("ge", &ge);
    tree->SetBranchAddress("gid", &gid);
    tree->SetBranchAddress("gts", &gts);

    std::vector<Hit> det0, det1;
    Long64_t previous = -1;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        tree->GetEntry(i);
        if (gts < previous || (gid != 0 && gid != 1)) {
            std::cerr << "Invalid channel or unordered timestamps" << std::endl;
            f->Close();
            return;
        }
        previous = gts;
        Hit hit;
        hit.ts = gts;
        if (gid == 0) {
            hit.energy = 0.2508 * ge - 24.0;
            det0.push_back(hit);
        } else {
            hit.energy = 0.27226 * ge + 0.64;
            det1.push_back(hit);
        }
    }
    f->Close();

    TH1D *hdt = new TH1D("hdt", "Timestamp difference;gts1-gts0 (ns);Pairs / 200 ns",
                          800, -80000, 80000);
    hdt->SetDirectory(nullptr);
    const Long64_t window = 80000; // ns
    Long64_t nPairs = 0;
    size_t first = 0;
    for (size_t i = 0; i < det0.size(); ++i) {
        while (first < det1.size() && det1[first].ts < det0[i].ts - window)
            ++first;
        for (size_t j = first; j < det1.size(); ++j) {
            Long64_t dt = det1[j].ts - det0[i].ts;
            if (dt > window) break;
            ++nPairs;
            hdt->Fill(dt);

            Double_t e0 = det0[i].energy;
            Double_t e1 = det1[j].energy;
            if (e0 <= 0 || e1 <= 0) continue; // sqrt 需要正能量
            Double_t D = double(dt) / 2.0;
            Double_t t0 = -D - 650.0 / std::sqrt(e0);
            Double_t t1 =  D - 1050.0 / std::sqrt(e1);
            Double_t T = t1 - t0;

            // TODO: 保存这一对击中，填写 walk 图与 prompt/random 能量图。
            // 其中 T 使用 notebook 时间道，不能直接标为 ns。
            (void)T;
        }
    }
    std::cout << "det0=" << det0.size() << ", det1=" << det1.size()
              << ", candidate pairs=" << nPairs << std::endl;
    TCanvas *c = new TCanvas("c", "time difference", 1000, 500);
    c->SetLogy();
    hdt->Draw("hist");
    c->SaveAs("student_dt_example.png");
}
