//triangles not M

// Pair-reference Dalitz Veff maps v2
// Uses Veff = |2 <cos(2 DeltaPhi)>|
// Output files:
//   DalitzVeff_v2_pair_HM.png
//   DalitzVeff_v2_pair_HL.png
//   DalitzVeff_v2_pair_ML.png

#include "process_simulation.C"
#include "process_simulation.h"

#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TText.h"
#include "TStyle.h"
#include "TMath.h"
#include "TVector3.h"
#include "TROOT.h"

#include <vector>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <limits>

void Dalitz_Veff_Pairwise_v2()
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    TFile *f = TFile::Open("3_100mil.root");
    if(!f || f->IsZombie()) {
        std::cerr << "cannot open file\n";
        return;
    }

    TTree *tree = (TTree*)f->Get("Hits");
    if(!tree) {
        std::cerr << "cannot find Hits tree\n";
        f->Close();
        delete f;
        return;
    }

    Int_t EventID, GammaIndex;
    Float_t px, py, pz;
    Float_t p_postx, p_posty, p_postz;
    Float_t VertexE, Theta;

    tree->SetBranchAddress("EventID", &EventID);
    tree->SetBranchAddress("GammaIndex", &GammaIndex);
    tree->SetBranchAddress("PreMomentumX", &px);
    tree->SetBranchAddress("PreMomentumY", &py);
    tree->SetBranchAddress("PreMomentumZ", &pz);
    tree->SetBranchAddress("PostMomentumX", &p_postx);
    tree->SetBranchAddress("PostMomentumY", &p_posty);
    tree->SetBranchAddress("PostMomentumZ", &p_postz);
    tree->SetBranchAddress("VertexE", &VertexE);
    tree->SetBranchAddress("Theta", &Theta);

    const int bins = 40;
    const double minEntries = 200.0;

    TH2D *hCount_v2[3];
    TH2D *hCosSum_v2[3];
    TH2D *hVeff_v2[3];

    for(int k=0; k<3; k++) {
        hCount_v2[k] = new TH2D(Form("hCount_v2_pair_%d", k),
                                Form("Dalitz counts v2 pair %d;x;y", k),
                                bins, -0.7, 0.7,
                                bins, -0.1, 1.1);

        hCosSum_v2[k] = new TH2D(Form("hCosSum_v2_pair_%d", k),
                                 Form("Cos2 sum v2 pair %d;x;y", k),
                                 bins, -0.7, 0.7,
                                 bins, -0.1, 1.1);

        hCount_v2[k]->SetDirectory(nullptr);
        hCosSum_v2[k]->SetDirectory(nullptr);
    }

    struct Hit {
        TVector3 pre;
        TVector3 post;
        double E;
        double TTheta;
    };

    std::vector<Hit> eventHits;
    Int_t currentEvent = -1;
    Long64_t nEntries = tree->GetEntries();

    const double thetaMin = 77.0;
    const double thetaMax = 87.0;

    auto ProcessEvent = [&](std::vector<Hit>& hits)
    {
        if(hits.size() != 3) return;

        std::sort(hits.begin(), hits.end(),
                  [](const Hit &a, const Hit &b){ return a.E > b.E; });

        const double Etot = hits[0].E + hits[1].E + hits[2].E;
        if(Etot <= 0.0) return;

        int pairs[3][2] = {
            {0,1}, // High-Mid
            {0,2}, // High-Low
            {1,2}  // Mid-Low
        };

        for(int pairIndex=0; pairIndex<3; pairIndex++) {
            int a = pairs[pairIndex][0];
            int b = pairs[pairIndex][1];
            int c = 3 - a - b;

            const TVector3& preA  = hits[a].pre;
            const TVector3& postA = hits[a].post;
            const TVector3& preB  = hits[b].pre;
            const TVector3& postB = hits[b].post;

            const double ThetaA = hits[a].TTheta;
            const double ThetaB = hits[b].TTheta;

            if(ThetaA < thetaMin || ThetaA > thetaMax) continue;
            if(ThetaB < thetaMin || ThetaB > thetaMax) continue;

            if(preA.Mag2() == 0.0 || postA.Mag2() == 0.0) continue;
            if(preB.Mag2() == 0.0 || postB.Mag2() == 0.0) continue;

            if(preA.Cross(postA).Mag2() == 0.0) continue;
            if(preB.Cross(postB).Mag2() == 0.0) continue;

            TVector3 refAxis = GetPhiReferenceAxis(preA, preB);

            double phiA = ComputePhiSP(preA, postA, refAxis);
            double phiB = ComputePhiSP(preB, postB, refAxis);

            if(!std::isfinite(phiA) || !std::isfinite(phiB)) continue;

            double dPhi = CalculateDPhiByOpeningAngle(phiA, phiB, preA, preB);
            if(!std::isfinite(dPhi)) continue;

            double cos2 = std::cos(2.0 * dPhi * TMath::DegToRad());

            double Ea = hits[a].E;
            double Eb = hits[b].E;
            double Ec = hits[c].E;

            double coords[3] = {
                Ea / Etot,
                Eb / Etot,
                Ec / Etot
            };

            for(int p0=0; p0<3; p0++) {
                for(int p1=0; p1<3; p1++) {
                    if(p1 == p0) continue;

                    int p2 = 3 - p0 - p1;

                    double x = (coords[p0] - coords[p1]) / std::sqrt(3.0);
                    double y = coords[p2];

                    if(x >= -0.6 && x <= 0.6 && y >= 0.0 && y <= 1.0) {
                        hCount_v2[pairIndex]->Fill(x, y);
                        hCosSum_v2[pairIndex]->Fill(x, y, cos2);
                    }
                }
            }
        }
    };

    std::cout << "Processing entries for Dalitz_Veff_Pairwise_v2...\n";

    for(Long64_t i=0; i<nEntries; i++) {
        tree->GetEntry(i);

        if(i % 1000000 == 0) {
            std::cout << "Entry " << i << " / " << nEntries << std::endl;
        }

        if(EventID != currentEvent) {
            if(currentEvent != -1) {
                ProcessEvent(eventHits);
            }

            eventHits.clear();
            currentEvent = EventID;
        }

        Hit h;
        h.pre.SetXYZ(px, py, pz);
        h.post.SetXYZ(p_postx, p_posty, p_postz);
        h.E = VertexE;
        h.TTheta = Theta;

        eventHits.push_back(h);
    }

    if(currentEvent != -1) {
        ProcessEvent(eventHits);
    }

    std::cout << "Finished event processing. Building Veff maps...\n";

    for(int k=0; k<3; k++) {
        hVeff_v2[k] = (TH2D*)hCount_v2[k]->Clone(Form("hVeff_v2_pair_%d", k));
        hVeff_v2[k]->Reset();
        hVeff_v2[k]->SetDirectory(nullptr);

        for(int i=1; i<=hCount_v2[k]->GetNbinsX(); i++) {
            for(int j=1; j<=hCount_v2[k]->GetNbinsY(); j++) {
                double N = hCount_v2[k]->GetBinContent(i,j);

                double Veff = -999.0;

                if(N >= minEntries) {
                    double meanCos = hCosSum_v2[k]->GetBinContent(i,j) / N;

                    Veff = std::fabs(2.0 * meanCos);

                    if(Veff > 1.0) Veff = 1.0;
                }

                hVeff_v2[k]->SetBinContent(i,j,Veff);
            }
        }
    }

    const char* pairNames[3] = {
        "HM",
        "HL",
        "ML"
    };

    const char* pairTitles[3] = {
        "High-Mid Pair",
        "High-Low Pair",
        "Mid-Low Pair"
    };

    const double zMin = 0.0;
    const double zMax = 0.25;

    for(int k=0; k<3; k++) {
        std::cout << "Drawing pair " << pairNames[k] << std::endl;

        TCanvas *c = new TCanvas(Form("cDalitzVeff_v2_%s", pairNames[k]),
                                 Form("Dalitz Veff v2 %s", pairNames[k]),
                                 1800, 1600);

        c->SetRightMargin(0.18);
        c->SetLeftMargin(0.12);
        c->SetBottomMargin(0.12);
        c->SetTopMargin(0.10);

        hVeff_v2[k]->SetTitle(Form("%s V_{eff} v2;x;y", pairTitles[k]));
        hVeff_v2[k]->GetZaxis()->SetTitle("V_{eff}");
        hVeff_v2[k]->GetZaxis()->SetTitleOffset(1.5);

        hVeff_v2[k]->SetMinimum(zMin);
        hVeff_v2[k]->SetMaximum(zMax);

        hVeff_v2[k]->Draw("COLZ");
        gPad->SetFixedAspectRatio();

        double vx1 =  1.0 / std::sqrt(3.0), vy1 = 0.0;
        double vx2 = -1.0 / std::sqrt(3.0), vy2 = 0.0;
        double vx3 =  0.0,                  vy3 = 1.0;

        TLine edge;
        edge.SetLineWidth(2);
        edge.SetLineColor(kBlack);

        edge.DrawLine(vx1, vy1, vx2, vy2);
        edge.DrawLine(vx2, vy2, vx3, vy3);
        edge.DrawLine(vx3, vy3, vx1, vy1);

        double cx = 0.0;
        double cy = 1.0 / 3.0;

        TLine axis;
        axis.SetLineStyle(2);
        axis.SetLineWidth(1);
        axis.SetLineColor(kBlack);

        axis.DrawLine(cx, cy, vx1, vy1);
        axis.DrawLine(cx, cy, vx2, vy2);
        axis.DrawLine(cx, cy, vx3, vy3);

        TText text;
        text.SetTextSize(0.03);
        text.SetTextAlign(22);
        text.SetTextColor(kBlack);

        text.DrawText(vx1, vy1 - 0.05, "T1/T");
        text.DrawText(vx2, vy2 - 0.05, "T2/T");
        text.DrawText(vx3, vy3 + 0.05, "T3/T");

        text.DrawText(vx1 + 0.05, vy1, "1");
        text.DrawText(vx2 - 0.05, vy2, "1");
        text.DrawText(vx3 + 0.05, vy3, "1");

        text.DrawText(vx1 / 2.0 + 0.05, 0.5, "0");
        text.DrawText(vx2 / 2.0 - 0.05, 0.5, "0");
        text.DrawText(vx3 / 2.0, -0.05, "0");

        std::cout << "Saving " << pairNames[k] << std::endl;

        c->SaveAs(Form("DalitzVeff_v2_pair_%s.png", pairNames[k]));

        std::cout << "Saved DalitzVeff_v2_pair_" << pairNames[k] << ".png" << std::endl;

        delete c;
    }

    std::cout << "Done: saved all Dalitz Veff v2 pair-reference maps.\n";

    f->Close();
    delete f;
}