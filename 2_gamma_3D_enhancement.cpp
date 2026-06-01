//3d map as in notebook
TFile *f = TFile::Open("dphi_theta_0_180_out.root");
if (!f || f->IsZombie()) { 
    std::cout << "Error opening file\n"; 
    return; 
}

const int nBins = 12;
double thetaMin = 0;
double thetaMax = 180;

//histogram
TH2D *hR = new TH2D("hR",
    "Enhancement ratio map;#theta_{1} (deg);#theta_{2} (deg);Enhancement ratio",
    nBins, thetaMin, thetaMax,
    nBins, thetaMin, thetaMax);

gStyle->SetOptStat(0);

//event loop to fill histogram
for (int i=0; i<nBins; i++){
    for (int j=0; j<nBins; j++){
        TString name = TString::Format("dPhi_SP_t1_%d_t2_%d", i, j);
        TH1D *h = (TH1D*)f->Get(name);
        if (!h) continue;
        if (h->Integral() < 200) continue; 
        h->Scale(1.0/h->Integral());
        
        TF1 *fitFunc = new TF1("fitFunc",
            "[0]*(1 + [1]*cos(2*x*TMath::DegToRad()))",
            -180, 180);
        fitFunc->SetParameters(1.0/360.0, 0.2);
        h->Fit(fitFunc,"QNR");
        
        double V = fitFunc->GetParameter(1);
        double Verr = fitFunc->GetParError(1);
        if (!std::isfinite(V) || fabs(V) >= 1) { delete fitFunc; continue; }
        double R = (1.0 - V)/(1.0 + V);
        hR->SetBinContent(i+1, j+1, R);
        hR->SetBinError(i+1, j+1, Verr);
        delete fitFunc;
    }
}

TCanvas *c = new TCanvas("c", "Enhancement R surface", 1200, 1200);

//theta range
hR->GetXaxis()->SetRangeUser(0, 180);
hR->GetYaxis()->SetRangeUser(0, 180);
hR->SetMinimum(0);
hR->SetMaximum(3);

//margins
gPad->SetRightMargin(0.15);
gPad->SetLeftMargin(0.12);
gPad->SetBottomMargin(0.12);
gPad->SetTopMargin(0.12);

//adjust axis titles
hR->GetXaxis()->SetTitleOffset(1.8);
hR->GetYaxis()->SetTitleOffset(2.0);
hR->GetZaxis()->SetTitleOffset(1.8);
hR->GetXaxis()->CenterTitle();
hR->GetYaxis()->CenterTitle();
hR->GetZaxis()->CenterTitle();
hR->GetZaxis()->SetTitle("Enhancement ratio");

//draw 3D surface
hR->Draw("SURF1");  // or "LEGO1" for bar-style

c->SaveAs("entanglement_R_surface_0_180.png");
std::cout << "3D Enhancement ratio surface saved as entanglement_R_surface_0_180.png\n";