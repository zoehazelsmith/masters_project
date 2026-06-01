//V, R, 3 Photons

//all sp maths functions (julien's code)
//include custom physics helper functions used for spin-polarisation analysis
#include "process_simulation.C"
#include "process_simulation.h"

//root libraries for reading files, trees, histograms and plotting
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TStyle.h"
#include "TMath.h"
#include "TVector3.h"

//standard c++ libraries
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>

void new1()
{
    //disable automatic fit statistics box on plots
    gStyle->SetOptFit(0);

    //disable histogram statistics box
    gStyle->SetOptStat(0);

    //open the root file containing the simulated detector hits
    TFile *f = TFile::Open("3_100mil.root");

    //check the file opened correctly
    if(!f || f->IsZombie()) { std::cerr << "Cannot open file\n"; return; }

    //get the tree named "Hits" which contains all photon interaction data
    TTree *tree = (TTree*)f->Get("Hits");

    //safety check in case the tree does not exist
    if(!tree) { std::cerr << "Cannot find Hits tree\n"; return; }

    //branches = variables stored in each row of the tree
    //each row corresponds to a photon hit in the detector

    Int_t EventID, GammaIndex;

    //photon momentum BEFORE the compton scatter
    Float_t px, py, pz;

    //photon momentum AFTER the compton scatter
    Float_t p_postx, p_posty, p_postz;

    //energy deposited at the interaction vertex
    Float_t VertexE, Theta;

    //connect the tree branches to local variables so they are filled each time getentry() is called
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

    //histograms to store delta phi correlations between photon pairs
    //180 bins covering full azimuth range -180 to 180 degrees
    TH1D *h_HighMid = new TH1D("h_HighMid","High-Mid Pair;#Delta#phi (deg);Normalised",180,-180,180);
    TH1D *h_HighLow = new TH1D("h_HighLow","High-Low Pair;#Delta#phi (deg);Normalised",180,-180,180);
    TH1D *h_MidLow  = new TH1D("h_MidLow","Mid-Low Pair;#Delta#phi (deg);Normalised",180,-180,180);

    //single-photon phi histograms
    TH1D *h_phiHigh = new TH1D("h_phiHigh","High energy photon;#phi (deg);Normalised",180,-180,180);
    TH1D *h_phiMid  = new TH1D("h_phiMid","Mid energy photon;#phi (deg);Normalised",180,-180,180);
    TH1D *h_phiLow  = new TH1D("h_phiLow","Low energy photon;#phi (deg);Normalised",180,-180,180);

    //structure representing a single photon hit
    struct Hit
    {
        TVector3 pre;   //incoming photon direction before compton scattering
        TVector3 post;  //outgoing photon direction after compton scattering
        double E;       //energy of the photon at the interaction vertex
        double TTheta;
    };

    //container storing all hits belonging to the current event
    std::vector<Hit> eventHits;

    //variable used to detect when we move to a new event
    Int_t currentEvent = -1;

    //total number of rows (hits) in the tree
    Long64_t nEntries = tree->GetEntries();

    //counter for number of valid events used in the analysis
    int nUsedEvents = 0;

    //compton scattering angle selection window
    const double thetaMin = 80.0;
    const double thetaMax = 85.0;

    //helper to process one complete event
    auto ProcessCurrentEvent = [&]()
    {
        //process only events with exactly 3 hits
        if(eventHits.size() != 3) return;

        nUsedEvents++;

        //sort photons by descending energy
        //index 0 = highest energy photon
        //index 1 = middle energy
        //index 2 = lowest energy
 

        //NO DALITZ CUT 

        //define photon pair combinations
        int pairs[3][2] = {{0,1},{0,2},{1,2}};

        //associate histogram for each pair
        TH1D* hists[3] = {h_HighMid,h_HighLow,h_MidLow};

        //loop over the three photon pairs
        for(int p = 0; p < 3; p++)
        {
            int a = pairs[p][0];
            int b = pairs[p][1];

            //incoming and outgoing momentum vectors
            const TVector3& preA  = eventHits[a].pre;
            const TVector3& postA = eventHits[a].post;

            const TVector3& preB  = eventHits[b].pre;
            const TVector3& postB = eventHits[b].post;

            const double ThetaA  = eventHits[a].TTheta;
            const double ThetaB  = eventHits[b].TTheta;

            //scattering window
            if(ThetaA < thetaMin || ThetaA > thetaMax) continue;
            if(ThetaB < thetaMin || ThetaB > thetaMax) continue;

            //reject zero vectors
            if(preA.Mag2() == 0 || postA.Mag2() == 0) continue;
            if(preB.Mag2() == 0 || postB.Mag2() == 0) continue;

            //reject degenerate scattering planes
            if(preA.Cross(postA).Mag2() == 0) continue;
            if(preB.Cross(postB).Mag2() == 0) continue;

            //build the reference axis separately for each photon pair
            TVector3 refAxis = GetPhiReferenceAxis(preA, preB);

            //compute azimuthal compton scattering angles
            double phiA = ComputePhiSP(preA, postA, refAxis);
            double phiB = ComputePhiSP(preB, postB, refAxis);

            //skip bad values
            if(!std::isfinite(phiA) || !std::isfinite(phiB))
                continue;

            //fill single-photon phi histograms only after validation
            if(a==0) h_phiHigh->Fill(phiA);
            if(a==1) h_phiMid->Fill(phiA);
            if(a==2) h_phiLow->Fill(phiA);

            if(b==0) h_phiHigh->Fill(phiB);
            if(b==1) h_phiMid->Fill(phiB);
            if(b==2) h_phiLow->Fill(phiB);

            //calculate delta phi between the two photons
            double dPhi = CalculateDPhiByOpeningAngle(phiA, phiB, preA, preB);

            //fill histogram for this photon pair
            hists[p]->Fill(dPhi);
        }
    };

    //main loop over every entry in the tree
    for(Long64_t i = 0; i < nEntries; i++)
    {
        //load the ith hit from the tree
        tree->GetEntry(i);

        //check if we have moved to a new event
        if(EventID != currentEvent)
        {
            //process previous event before starting a new one
            if(currentEvent != -1)
                ProcessCurrentEvent();

            //clear hit list to start storing next event
            eventHits.clear();

            //update current event id
            currentEvent = EventID;
        }

        //store the current hit into the event container
        Hit h;

        //set incoming momentum vector
        h.pre.SetXYZ(px,py,pz);

        //set outgoing momentum vector
        h.post.SetXYZ(p_postx,p_posty,p_postz);

        //store photon energy
        //sort by vertex e
        h.E = VertexE;

        h.TTheta = Theta;

        //add hit to the current event
        eventHits.push_back(h);
    }

    //process the final event after the loop finishes
    if(currentEvent != -1)
        ProcessCurrentEvent();

    //print number of entries in each histogram
    std::cout<<"HighMid entries: "<<h_HighMid->GetEntries()<<std::endl;
    std::cout<<"HighLow entries: "<<h_HighLow->GetEntries()<<std::endl;
    std::cout<<"MidLow entries: "<<h_MidLow->GetEntries()<<std::endl;

    //array for looping over pair histograms
    TH1D* hList[3] = {h_HighMid,h_HighLow,h_MidLow};
    const char* outNames[3] = {"HighMid_Theta80_85_NoDalitz",
                               "HighLow_Theta80_85_NoDalitz",
                               "MidLow_Theta80_85_NoDalitz"};

    for(int i=0;i<3;i++)
    {
        //normalise histogram to probability distribution
        if(hList[i]->Integral()>0)
            hList[i]->Scale(1.0/hList[i]->Integral());

        //fit function describing expected polarisation modulation
        TF1* fit =
            new TF1(Form("fit_%d",i),
                    "[0]*(1 - [1]*cos(2*x*TMath::DegToRad()))",
                    -180,180);

        //perform fit quietly
        hList[i]->Fit(fit,"RQ");

        //visibility parameter extracted from fit
        double V = fit->GetParameter(1);
        double Verr = fit->GetParError(1);

        //convert visibility into entanglement witness ratio
        double R = (1 - V)/(1 + V);

        //propagate uncertainty
        double Rerr = 2.0/((1+V)*(1+V))*Verr;

        std::cout<<hList[i]->GetTitle()
                 <<" -> V: "<<V<<" +/- "<<Verr
                 <<" | R: "<<R<<" +/- "<<Rerr<<std::endl;

        //create canvas for plotting
        TCanvas* c =
            new TCanvas(Form("c_%s",outNames[i]),outNames[i],1600,1200);

        c->SetLeftMargin(0.15);
        c->SetBottomMargin(0.12);

        //draw histogram
        hList[i]->SetLineColor(kRed);
        hList[i]->SetLineWidth(2);
        hList[i]->Draw("HIST");

        //draw fitted function
        fit->SetLineColor(kBlack);
        fit->SetLineWidth(2);
        fit->Draw("SAME");

        //save plot as png
        c->SaveAs(Form("%s.png",outNames[i]));
    }

    //single-photon phi histograms
    TH1D* hPhiList[3] = {h_phiHigh,h_phiMid,h_phiLow};
    const char* phiNames[3] = {"PhiHigh_Theta80_85_NoDalitz",
                               "PhiMid_Theta80_85_NoDalitz",
                               "PhiLow_Theta80_85_NoDalitz"};

    for(int i=0;i<3;i++)
    {
        if(hPhiList[i]->Integral()>0)
            hPhiList[i]->Scale(1.0/hPhiList[i]->Integral());

        TF1* fitPhi =
            new TF1(Form("fitPhi_%d",i),
                    "[0]*(1 + [1]*cos(2*x*TMath::DegToRad()))",
                    -180,180);

        hPhiList[i]->Fit(fitPhi,"RQ");

        double V = fitPhi->GetParameter(1);
        double Verr = fitPhi->GetParError(1);

        double R = (1 + V)/(1 - V);
        double Rerr = 2.0/((1-V)*(1-V))*Verr;

        std::cout<<hPhiList[i]->GetTitle()
                 <<" -> V: "<<V<<" +/- "<<Verr
                 <<" | R: "<<R<<" +/- "<<Rerr<<std::endl;

        TCanvas* c =
            new TCanvas(Form("c_%s",phiNames[i]),phiNames[i],1600,1200);

        c->SetLeftMargin(0.15);
        c->SetBottomMargin(0.12);

        hPhiList[i]->SetLineColor(kBlue);
        hPhiList[i]->SetLineWidth(2);
        hPhiList[i]->Draw("E1");

        fitPhi->SetLineColor(kBlack);
        fitPhi->SetLineWidth(2);
        fitPhi->Draw("SAME");

        c->SaveAs(Form("%snew.png",phiNames[i]));
    }

    //close the root file
    f->Close();
}