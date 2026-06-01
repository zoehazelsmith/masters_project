//Dalitz triangle, with energies

// ROOT classes and libraries
#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TText.h"
#include "TMarker.h"
#include <vector>
#include <iostream>
#include <cmath>

void Dalitz_Centered_Fixed(const char* filename = "3_100mil.root") {

    //ROOT file
    TFile *file = TFile::Open(filename, "READ");
    if (!file || file->IsZombie()) {
        std::cerr << "Cannot open file\n";
        return;
    }

    TTree *hits = (TTree*)file->Get("Hits");
    if (!hits) {
        std::cerr << "Cannot find Hits tree\n";
        return;
    }

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    //branches
    int EventID, GammaIndex;
    float VertexE;

    hits->SetBranchAddress("EventID", &EventID);
    hits->SetBranchAddress("GammaIndex", &GammaIndex);
    hits->SetBranchAddress("VertexE", &VertexE);

    double xmax = 1.1;
    double ymax = 1.;

    TH2D *hDalitz = new TH2D("hDalitz","Dalitz Plot; x; y",
        400, -xmax, xmax,
        400, 0.0, ymax);

    int currentEvent = -1;
    std::vector<double> E;
    Long64_t nEntries = hits->GetEntries();

    //event loop
    for (Long64_t i = 0; i < nEntries; ++i) {
        hits->GetEntry(i);
        if (GammaIndex < 0 || GammaIndex > 2) continue;

        if (EventID != currentEvent) {
            if (currentEvent >= 0 && E.size() == 3) {
                double E1 = E[0];
                double E2 = E[1];
                double E3 = E[2];
                double Etot = E1 + E2 + E3;

                if (Etot > 0) {
                    double l1 = E1 / Etot;
                    double l2 = E2 / Etot;
                    double l3 = E3 / Etot;

                    // --- UNCENTERED mapping ---
                    double x = (1.0/std::sqrt(3.0)) * (l1 - l2);
                    double y = l3;

                    hDalitz->Fill(x, y);
                }
            }
            currentEvent = EventID;
            E.clear();
        }

        E.push_back(VertexE);
    }

    TCanvas *c = new TCanvas("c", "Dalitz Plot", 800, 700);
    hDalitz->Draw("COLZ");

    //vertices
    double vx1 =  1.0/std::sqrt(3.0);  double vy1 = 0.0;  // T1
    double vx2 = -1.0/std::sqrt(3.0);  double vy2 = 0.0;  // T2
    double vx3 =  0.0;                 double vy3 = 1.0;  // T3 (top)

    //edges
    TLine edge;
    edge.SetLineWidth(2);

    edge.DrawLine(vx1, vy1, vx2, vy2);
    edge.DrawLine(vx2, vy2, vx3, vy3);
    edge.DrawLine(vx3, vy3, vx1, vy1);

    //axes
    TLine axis;
    axis.SetLineStyle(2);
    axis.SetLineWidth(1);

    axis.DrawLine(vx2 / 2.0, 0.5, vx1, vy1);
    axis.DrawLine(vx1 / 2.0, 0.5, vx2, vy2);
    axis.DrawLine(vx3 / 2.0, 0.0, vx3, vy3);

    TText text;
    text.SetTextSize(0.03);
    text.SetTextAlign(22);

    text.DrawText(vx1, vy1 - 0.05, "T1/T");
    text.DrawText(vx2, vy2 - 0.05, "T2/T");
    text.DrawText(vx3, vy3 + 0.05, "T3/T");

    c->SaveAs("Dalitz_One.png");

    std::cout << "Dalitz plot saved as Dalitz_One.png\n";

    file->Close();
}