//new spin modulations with decay plane limit

//new enhacnement plots for m

#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TStyle.h"
#include "TMath.h"
#include "TVector3.h"
#include "TLegend.h"

#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <limits>

// hit info
struct Hit
{
    TVector3 pre;   // incoming momentum
    TVector3 post;  // scattered momentum
    double E;       // energy
    double TTheta;  // scatter angle
};

// histograms for pairs
struct HistSet
{
    TH1D* hHighMid = nullptr;
    TH1D* hHighLow = nullptr;
    TH1D* hMidLow  = nullptr;
};

// fit summary
struct FitSummary
{
    double V = std::numeric_limits<double>::quiet_NaN();
    double Verr = std::numeric_limits<double>::quiet_NaN();
    double absV = std::numeric_limits<double>::quiet_NaN();

    double enhancement = std::numeric_limits<double>::quiet_NaN();     // r
    double enhancementErr = std::numeric_limits<double>::quiet_NaN();  // error in r
};

// wrap angle into [-180,180)
double WrapTo180(double angleDeg)
{
    double wrapped = std::fmod(angleDeg + 180.0, 360.0);
    if (wrapped < 0.0) wrapped += 360.0;
    return wrapped - 180.0;
}

// phi = angle between scatter plane and spin-axis frame
double ComputePhiSpinAxis(const TVector3 &preMomentum,
                          const TVector3 &postMomentum,
                          const TVector3 &spinAxis)
{
    if(preMomentum.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();
    if(postMomentum.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();
    if(spinAxis.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();

    TVector3 normal = preMomentum.Cross(postMomentum);
    if(normal.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();
    normal = normal.Unit();

    TVector3 zAxis = spinAxis.Unit();

    TVector3 seedX(1.0, 0.0, 0.0);
    if(std::fabs(zAxis.Dot(seedX)) > 0.99) {
        seedX = TVector3(0.0, 1.0, 0.0);
    }

    TVector3 xAxis = seedX - seedX.Dot(zAxis) * zAxis;
    if(xAxis.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();
    xAxis = xAxis.Unit();

    TVector3 yAxis = zAxis.Cross(xAxis);
    if(yAxis.Mag2() == 0.0) return std::numeric_limits<double>::quiet_NaN();
    yAxis = yAxis.Unit();

    const double xComp = normal.Dot(xAxis);
    const double yComp = normal.Dot(yAxis);

    return std::atan2(yComp, xComp) * TMath::RadToDeg();
}

// delta phi between two photons
double CalculateDPhiDifference(double phi0, double phi1)
{
    return WrapTo180(phi0 - phi1);
}

HistSet ProcessFile(const char* filename, const char* tag)
{
    TFile *f = TFile::Open(filename);
    if(!f || f->IsZombie()) {
        std::cerr << "cannot open file: " << filename << "\n";
        return {};
    }

    TTree *tree = (TTree*)f->Get("Hits");
    if(!tree) {
        std::cerr << "no hits tree: " << filename << "\n";
        f->Close();
        return {};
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

    HistSet hs;

    // 90 bins
    hs.hHighMid = new TH1D(Form("hHighMid_%s", tag),
                           Form("High-Mid Energy Photon Pair (#phi_{A}-#phi_{B}) %s;#Delta#phi (deg);Fraction of total counts", tag),
                           90, -180, 180);

    hs.hHighLow = new TH1D(Form("hHighLow_%s", tag),
                           Form("High-Low Energy Photon Pair (#phi_{A}-#phi_{B}) %s;#Delta#phi (deg);Fraction of total counts", tag),
                           90, -180, 180);

    hs.hMidLow = new TH1D(Form("hMidLow_%s", tag),
                          Form("Mid-Low Energy Photon Pair (#phi_{A}-#phi_{B}) %s;#Delta#phi (deg);Fraction of total counts", tag),
                          90, -180, 180);

    hs.hHighMid->SetDirectory(nullptr);
    hs.hHighLow->SetDirectory(nullptr);
    hs.hMidLow->SetDirectory(nullptr);

    std::vector<Hit> eventHits;
    Int_t currentEvent = -1;
    Long64_t nEntries = tree->GetEntries();
    int nUsedEvents = 0;

    const double thetaMin = 77.0;
    const double thetaMax = 87.0;
    const TVector3 spinAxis(0.0, 0.0, 1.0);

    auto ProcessEvent = [&](std::vector<Hit>& hits)
    {
     	if(hits.size() != 3) return;

        std::sort(hits.begin(), hits.end(),
                  [](const Hit &a, const Hit &b){ return a.E > b.E; });

        const double Etot = hits[0].E + hits[1].E + hits[2].E;
        if(Etot <= 0.0) return;

        // const double x_max = 2.0 * hits[0].E / Etot;
        // const double x_mid = 2.0 * hits[1].E / Etot;

        //if(!(x_max > 0.6 && x_mid > 0.6)) return;

        TVector3 k1 = hits[0].pre;
        TVector3 k2 = hits[1].pre;
        TVector3 k3 = hits[2].pre;

        if(k1.Mag2() < 1e-14 || k2.Mag2() < 1e-14 || k3.Mag2() < 1e-14) return;

        TVector3 nPlane = k1.Cross(k2) + k2.Cross(k3) + k3.Cross(k1);

        if(nPlane.Mag2() < 1e-6) return;

        nPlane = nPlane.Unit();

        double cosThetaPlane = std::fabs(nPlane.Dot(spinAxis));
        //parallel to decay plane normal
        if(cosThetaPlane < 0.7) return;

        nUsedEvents++;

        double phiVals[3] = {
            std::numeric_limits<double>::quiet_NaN(),
            std::numeric_limits<double>::quiet_NaN(),
            std::numeric_limits<double>::quiet_NaN()
        };

	bool passTheta[3] = {false, false, false};

        for(int a = 0; a < 3; a++)
        {
            if(hits[a].TTheta < thetaMin || hits[a].TTheta > thetaMax) continue;

            const double phiA = ComputePhiSpinAxis(hits[a].pre, hits[a].post, spinAxis);
            if(!std::isfinite(phiA)) continue;

            phiVals[a] = phiA;
            passTheta[a] = true;
        }

	int pairs[3][2] = {{0,1},{0,2},{1,2}};
        TH1D* pairHists[3] = {hs.hHighMid, hs.hHighLow, hs.hMidLow};

        for(int p = 0; p < 3; p++)
        {
            const int a = pairs[p][0];
            const int b = pairs[p][1];

            if(!passTheta[a] || !passTheta[b]) continue;
            if(!std::isfinite(phiVals[a]) || !std::isfinite(phiVals[b])) continue;

            const double dPhi = CalculateDPhiDifference(phiVals[a], phiVals[b]);
            if(std::isfinite(dPhi)) {
                pairHists[p]->Fill(dPhi);
            }
	}
    };

    for(Long64_t i = 0; i < nEntries; i++)
    {
     	tree->GetEntry(i);

        if(EventID != currentEvent)
        {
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

    std::cout << "\nfile: " << filename << "\n";
    std::cout << "used events: " << nUsedEvents << "\n";
    std::cout << "highmid entries: " << hs.hHighMid->GetEntries() << "\n";
    std::cout << "highlow entries: " << hs.hHighLow->GetEntries() << "\n";
    std::cout << "midlow entries: "  << hs.hMidLow->GetEntries()  << "\n";

    f->Close();
    delete f;

    return hs;
}

// fit cos(2 dphi)
TF1* FitHistogram(TH1D* h, const char* fitName)
{
    if(!h) return nullptr;

    // normalise to total counts
    if(h->Integral() > 0.0) {
        h->Scale(1.0 / h->Integral());
    }

    TF1* fit = new TF1(fitName,
                       "[0]*(1 + [1]*cos(2*x*TMath::DegToRad()))",
                       -180, 180);

    // for fraction-per-bin histograms, flat level is ~1/Nbins
    fit->SetParameters(1.0 / h->GetNbinsX(), 0.01);
    h->Fit(fit, "RQ");

    return fit;
}

FitSummary GetFitSummary(TF1* fit)
{
    FitSummary out;
    if(!fit) return out;

    out.V = fit->GetParameter(1);
    out.Verr = fit->GetParError(1);
    out.absV = std::fabs(out.V);

    const double denom = 1.0 - out.V;
    if(std::fabs(denom) > 1e-12) {
        // r = (1+V)/(1-V)
        out.enhancement = (1.0 + out.V) / denom;

        // error propagation:
        // dr/dV = 2/(1-V)^2
        out.enhancementErr = std::fabs(2.0 / (denom * denom)) * out.Verr;
    }

    return out;
}

void PrintFitResult(const char* label, TF1* fit)
{
    if(!fit) return;

    FitSummary s = GetFitSummary(fit);

    std::cout << label
              << " -> V: " << s.V
              << " +/- " << s.Verr
              << ", |V|: " << s.absV;

    if(std::isfinite(s.enhancement)) {
        std::cout << ", enhancement ratio r=(1+V)/(1-V): "
                  << s.enhancement
                  << " +/- " << s.enhancementErr;
    } else {
	std::cout << ", enhancement ratio r=(1+V)/(1-V): undefined";
    }

    std::cout << "\n";
}

void StyleHist(TH1D* h, int color)
{
    if(!h) return;
    h->SetLineColor(color);
    h->SetLineWidth(2);
}

void DrawComparisonCanvas(const char* canvasName,
                          const char* title,
                          TH1D* h0, TF1* f0,
                          TH1D* h1, TF1* f1,
                          TH1D* hm1, TF1* fm1)
{
    TCanvas* c = new TCanvas(canvasName, canvasName, 1600, 1200);

    c->SetLeftMargin(0.12);
    c->SetRightMargin(0.06);
    c->SetBottomMargin(0.12);
    c->SetTopMargin(0.10);

    double ymin = std::min({h0->GetMinimum(), h1->GetMinimum(), hm1->GetMinimum()});
    h0->SetMinimum(ymin - 0.0005);
    double ymax = std::max({h0->GetMaximum(), h1->GetMaximum(), hm1->GetMaximum()});
    h0->SetMaximum(ymax + 0.0005);
    h0->SetTitle(title);
    h0->Draw("HIST");
    h1->Draw("HIST SAME");
    hm1->Draw("HIST SAME");

    if(f0)  { f0->SetLineColor(kRed);	   f0->Draw("SAME"); }
    if(f1)  { f1->SetLineColor(kBlue);     f1->Draw("SAME"); }
    if(fm1) { fm1->SetLineColor(kGreen+2); fm1->Draw("SAME"); }

    TLegend* leg = new TLegend(0.60, 0.68, 0.88, 0.88);
    leg->AddEntry(h0,  "M = 0",  "l");
    leg->AddEntry(h1,  "M = +1", "l");
    leg->AddEntry(hm1, "M = -1", "l");
    leg->Draw();

    c->SaveAs(Form("%s.png", canvasName));
}

void SP_MidLowDiff_Compare2_PARALLELTONORM_new()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    HistSet m0  = ProcessFile("100mil_M0.root",  "M0");
    HistSet m1  = ProcessFile("100mil_M1.root",  "M1");
    HistSet mm1 = ProcessFile("100mil_M-1.root", "Mm1");

    StyleHist(m0.hHighMid,  kRed);
    StyleHist(m1.hHighMid,  kBlue);
    StyleHist(mm1.hHighMid, kGreen+2);

    StyleHist(m0.hHighLow,  kRed);
    StyleHist(m1.hHighLow,  kBlue);
    StyleHist(mm1.hHighLow, kGreen+2);

    StyleHist(m0.hMidLow,   kRed);
    StyleHist(m1.hMidLow,   kBlue);
    StyleHist(mm1.hMidLow,  kGreen+2);

    TF1* fitHighMid_M0  = FitHistogram(m0.hHighMid,  "fitHighMid_M0");
    TF1* fitHighMid_M1  = FitHistogram(m1.hHighMid,  "fitHighMid_M1");
    TF1* fitHighMid_Mm1 = FitHistogram(mm1.hHighMid, "fitHighMid_Mm1");

    TF1* fitHighLow_M0  = FitHistogram(m0.hHighLow,  "fitHighLow_M0");
    TF1* fitHighLow_M1  = FitHistogram(m1.hHighLow,  "fitHighLow_M1");
    TF1* fitHighLow_Mm1 = FitHistogram(mm1.hHighLow, "fitHighLow_Mm1");

    TF1* fitMidLow_M0   = FitHistogram(m0.hMidLow,   "fitMidLow_M0");
    TF1* fitMidLow_M1   = FitHistogram(m1.hMidLow,   "fitMidLow_M1");
    TF1* fitMidLow_Mm1  = FitHistogram(mm1.hMidLow,  "fitMidLow_Mm1");

    std::cout << "\n=== high-mid diff fits ===\n";
    PrintFitResult("M=0",  fitHighMid_M0);
    PrintFitResult("M=+1", fitHighMid_M1);
    PrintFitResult("M=-1", fitHighMid_Mm1);

    std::cout << "\n=== high-low diff fits ===\n";
    PrintFitResult("M=0",  fitHighLow_M0);
    PrintFitResult("M=+1", fitHighLow_M1);
    PrintFitResult("M=-1", fitHighLow_Mm1);

    std::cout << "\n=== mid-low diff fits ===\n";
    PrintFitResult("M=0",  fitMidLow_M0);
    PrintFitResult("M=+1", fitMidLow_M1);
    PrintFitResult("M=-1", fitMidLow_Mm1);

    DrawComparisonCanvas("Compare_HighMid_diff_PERPTONORM",
                         "High-Mid Energy Photon Pair (#phi_{A}-#phi_{B});#Delta#phi (deg);Fraction of events",
                         m0.hHighMid, fitHighMid_M0,
                         m1.hHighMid, fitHighMid_M1,
                         mm1.hHighMid, fitHighMid_Mm1);

    DrawComparisonCanvas("Compare_HighLow_diff_PERPTONORM",
                         "High-Low Energy Photon Pair (#phi_{A}-#phi_{B});#Delta#phi (deg);Fraction of events",
                         m0.hHighLow, fitHighLow_M0,
                         m1.hHighLow, fitHighLow_M1,
                         mm1.hHighLow, fitHighLow_Mm1);

    DrawComparisonCanvas("Compare_MidLow_diff_PERPTONORM",
                         "Mid-Low Energy Photon Pair (#phi_{A}-#phi_{B});#Delta#phi (deg);Fraction of events",
                         m0.hMidLow, fitMidLow_M0,
                         m1.hMidLow, fitMidLow_M1,
                         mm1.hMidLow, fitMidLow_Mm1);
}












