// Pair-reference Dalitz phase-independent R maps (no M substate)
// Uses full second-harmonic amplitude:
// Vamp = 2 * sqrt(<cos(2Δφ)>^2 + <sin(2Δφ)>^2)
// R = (1 + Vamp) / (1 - Vamp)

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

void Dalitz_Ramp_Pairwise_NoM_new()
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

    TH2D *hCount[3];
    TH2D *hCosSum[3];
    TH2D *hSinSum[3];
    TH2D *hR[3];

    for(int k=0; k<3; k++) {
        hCount[k] = new TH2D(Form("hCount_pair_%d", k),
                             Form("Dalitz counts pair %d;x;y", k),
                             bins, -0.7, 0.7,
                             bins, -0.1, 1.1);

        hCosSum[k] = new TH2D(Form("hCosSum_pair_%d", k),
                              Form("cos(2Δφ) sum pair %d;x;y", k),
                              bins, -0.7, 0.7,
                              bins, -0.1, 1.1);

        hSinSum[k] = new TH2D(Form("hSinSum_pair_%d", k),
                              Form("sin(2Δφ) sum pair %d;x;y", k),
                              bins, -0.7, 0.7,
                              bins, -0.1, 1.1);

        hCount[k]->SetDirectory(nullptr);
        hCosSum[k]->SetDirectory(nullptr);
        hSinSum[k]->SetDirectory(nullptr);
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

        double Etot = hits[0].E + hits[1].E + hits[2].E;
        if(Etot <= 0.0) return;

        int pairs[3][2] = {
            {0,1}, {0,2}, {1,2}
        };

        for(int pairIndex=0; pairIndex<3; pairIndex++) {

            int a = pairs[pairIndex][0];
            int b = pairs[pairIndex][1];
            int c = 3 - a - b;

            const TVector3& preA  = hits[a].pre;
            const TVector3& postA = hits[a].post;
            const TVector3& preB  = hits[b].pre;
            const TVector3& postB = hits[b].post;

            if(preA.Mag2()==0 || postA.Mag2()==0) continue;
            if(preB.Mag2()==0 || postB.Mag2()==0) continue;

            TVector3 refAxis = GetPhiReferenceAxis(preA, preB);

            double phiA = ComputePhiSP(preA, postA, refAxis);
            double phiB = ComputePhiSP(preB, postB, refAxis);

            if(!std::isfinite(phiA) || !std::isfinite(phiB)) continue;

            double dPhi = CalculateDPhiByOpeningAngle(phiA, phiB, preA, preB);
            if(!std::isfinite(dPhi)) continue;

            double angle = 2.0 * dPhi * TMath::DegToRad();

            double cos2 = std::cos(angle);
            double sin2 = std::sin(angle);

            double coords[3] = {
                hits[a].E / Etot,
                hits[b].E / Etot,
                hits[c].E / Etot
            };

            for(int p0=0; p0<3; p0++) {
                for(int p1=0; p1<3; p1++) {
                    if(p1 == p0) continue;

                    int p2 = 3 - p0 - p1;

                    double x = (coords[p0] - coords[p1]) / std::sqrt(3.0);
                    double y = coords[p2];


                    hCount[pairIndex]->Fill(x,y);
                    hCosSum[pairIndex]->Fill(x,y,cos2);
                    hSinSum[pairIndex]->Fill(x,y,sin2);

                }
            }
        }
    };

    for(Long64_t i=0;i<nEntries;i++){
        tree->GetEntry(i);

        if(EventID != currentEvent){
            if(currentEvent != -1){
                ProcessEvent(eventHits);
            }
            eventHits.clear();
            currentEvent = EventID;
        }

        Hit h;
        h.pre.SetXYZ(px,py,pz);
        h.post.SetXYZ(p_postx,p_posty,p_postz);
        h.E = VertexE;
        h.TTheta = Theta;

        eventHits.push_back(h);
    }

    if(currentEvent != -1){
        ProcessEvent(eventHits);
    }

    // Build R maps
    for(int k=0;k<3;k++){
        hR[k] = (TH2D*)hCount[k]->Clone(Form("hR_pair_%d",k));
        hR[k]->Reset();

        for(int i=1;i<=hCount[k]->GetNbinsX();i++){
            for(int j=1;j<=hCount[k]->GetNbinsY();j++){

                double N = hCount[k]->GetBinContent(i,j);

                if(N >= minEntries){
                    double meanCos = hCosSum[k]->GetBinContent(i,j)/N;
                    double meanSin = hSinSum[k]->GetBinContent(i,j)/N;

                    double Vamp = 2.0 * std::sqrt(meanCos*meanCos + meanSin*meanSin);

                    if(!std::isfinite(Vamp) || Vamp>=1.0) continue;

                    double R = (1.0 + Vamp)/(1.0 - Vamp);

                    hR[k]->SetBinContent(i,j,R);
                }
            }
        }
    }

    const char* pairTitles[3] = {
        "High-Mid",
        "High-Low",
        "Mid-Low"
    };

    for(int k=0;k<3;k++){

        TCanvas *c = new TCanvas(Form("c_%d",k),"",1600,1400);
        c->SetRightMargin(0.18);

        hR[k]->SetTitle(Form("%s Pair;x;y",pairTitles[k]));

        hR[k]->GetZaxis()->SetTitle("Enhancement Ratio");
        hR[k]->GetZaxis()->SetTitleOffset(1.5);

        hR[k]->SetMinimum(1.0);
        hR[k]->SetMaximum(1.2);

        hR[k]->Draw("COLZ");
        gPad->SetFixedAspectRatio();

        double vx1 =  1.0/std::sqrt(3.0), vy1 = 0.0;
        double vx2 = -1.0/std::sqrt(3.0), vy2 = 0.0;
        double vx3 =  0.0,                vy3 = 1.0;

        TLine edge;
        edge.SetLineWidth(2);
        edge.SetLineColor(kBlack);

        edge.DrawLine(vx1, vy1, vx2, vy2);
        edge.DrawLine(vx2, vy2, vx3, vy3);
        edge.DrawLine(vx3, vy3, vx1, vy1);

        TLine axis;
        axis.SetLineStyle(2);
        axis.SetLineWidth(1);
        axis.SetLineColor(kBlack);

        axis.DrawLine(vx2 / 2.0, 0.5, vx1, vy1);
        axis.DrawLine(vx1 / 2.0, 0.5, vx2, vy2);
        axis.DrawLine(vx3 / 2.0, 0.0, vx3, vy3);

        TText text;
        text.SetTextSize(0.03);
        text.SetTextAlign(22);
        text.SetTextColor(kBlack);

        text.DrawText(vx1, vy1-0.05, "T1/T");
        text.DrawText(vx2, vy2-0.05, "T2/T");
        text.DrawText(vx3, vy3+0.05, "T3/T");

        text.DrawText(vx1+0.05, vy1, "1");
        text.DrawText(vx2-0.05, vy2, "1");
        text.DrawText(vx3+0.05, vy3, "1");

        text.DrawText(vx1/2.0+0.05, 0.5, "0");
        text.DrawText(vx2/2.0-0.05, 0.5, "0");
        text.DrawText(vx3/2.0, -0.05, "0");

        c->SaveAs(Form("Dalitz_R_pair_%d_new.png",k));
        delete c;
    }

    std::cout << "Saved non-M Dalitz R maps.\n";

    f->Close();
    delete f;
}