//triangle process_simulation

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

#include <vector>
#include <algorithm>
#include <iostream>
#include <cmath>

void TRI() {

    gStyle->SetOptStat(0);

    TFile *f = TFile::Open("3_100mil.root");
    if(!f || f->IsZombie()) { std::cerr << "cannot open file\n"; return; }

    TTree *tree = (TTree*)f->Get("Hits");
    if(!tree) { std::cerr << "cannot find Hits tree\n"; return; }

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

    const int bins = 80;
    TH2D *hCount[3];
    TH2D *hCosSum[3];
    TH2D *hEnh[3];

    for(int k=0;k<3;k++){
        hCount[k] = new TH2D(Form("hCount_%d",k),
                             Form("Dalitz counts pair %d;x;y",k),
                             bins,-0.7,0.7,bins,-0.1,1.1);
        hCosSum[k] = new TH2D(Form("hCosSum_%d",k),
                              Form("sum cos(2#Delta#phi) pair %d;x;y",k),
                              bins,-0.7,0.7,bins,-0.1,1.1);
    }

    struct Hit { TVector3 pre; TVector3 post; double E; double TTheta; };
    std::vector<Hit> eventHits;
    Int_t currentEvent = -1;
    Long64_t nEntries = tree->GetEntries();
    const double thetaMin = 77.0, thetaMax = 87.0;

    //event loop
    for(Long64_t i=0;i<nEntries;i++){
        tree->GetEntry(i);

        if(EventID != currentEvent){
            if(eventHits.size()==3){
                std::sort(eventHits.begin(),eventHits.end(),
                          [](const Hit &a,const Hit &b){ return a.E>b.E; });

                TVector3 refAxis = eventHits[0].pre.Cross(eventHits[1].pre);
                if(refAxis.Mag2()==0) refAxis = GetPhiReferenceAxis(eventHits[0].pre,eventHits[1].pre);
                refAxis = refAxis.Unit();

                for(int a=0;a<3;a++){
                    for(int b=a+1;b<3;b++){
                        int pairIndex=-1;
                        if(a==0 && b==1) pairIndex=0;
                        if(a==0 && b==2) pairIndex=1;
                        if(a==1 && b==2) pairIndex=2;

                        const TVector3& preA = eventHits[a].pre;
                        const TVector3& postA = eventHits[a].post;
                        const TVector3& preB = eventHits[b].pre;
                        const TVector3& postB = eventHits[b].post;

                        double ThetaA = eventHits[a].TTheta;
                        double ThetaB = eventHits[b].TTheta;
                        if(ThetaA<thetaMin||ThetaA>thetaMax||ThetaB<thetaMin||ThetaB>thetaMax) continue;

                        double phiA = ComputePhiSP(preA,postA,refAxis);
                        double phiB = ComputePhiSP(preB,postB,refAxis);
                        if(!std::isfinite(phiA)||!std::isfinite(phiB)) continue;

                        double dPhi = CalculateDPhiByOpeningAngle(phiA,phiB,preA,preB);
                        double cos2 = cos(2*dPhi*TMath::DegToRad());

                        int c=3-a-b;
                        double Ea=eventHits[a].E, Eb=eventHits[b].E, Ec=eventHits[c].E;
                        double Etot=Ea+Eb+Ec;
                        if(Etot<=0) continue;
                        double coords[3]={Ea/Etot, Eb/Etot, Ec/Etot};

                        for(int p0=0;p0<3;p0++){
                            for(int p1=0;p1<3;p1++){
                                if(p1==p0) continue;
                                int p2=3-p0-p1;
                                double x=(coords[p0]-coords[p1])/sqrt(3.0);
                                double y=coords[p2];
                                if(x>=-0.6 && x<=0.6 && y>=0 && y<=1){
                                    hCount[pairIndex]->Fill(x,y);
                                    hCosSum[pairIndex]->Fill(x,y,cos2);
                                }
                            }
                        }
                    }
                }
            }
            eventHits.clear();
            currentEvent = EventID;
        }

        Hit h; h.pre.SetXYZ(px,py,pz); h.post.SetXYZ(p_postx,p_posty,p_postz); h.E=VertexE; h.TTheta=Theta;
        eventHits.push_back(h);
    }

    //enhancement
    for(int k=0;k<3;k++){
        hEnh[k]=(TH2D*)hCount[k]->Clone(Form("hEnh_%d",k));
        hEnh[k]->Reset();

        for(int i=1;i<=hCount[k]->GetNbinsX();i++){
            for(int j=1;j<=hCount[k]->GetNbinsY();j++){
                double N=hCount[k]->GetBinContent(i,j);

                double meanCos = 0.0;
                double R = 0.0;

                if(N >= 10){
                    meanCos = hCosSum[k]->GetBinContent(i,j)/N;
                    double V = -meanCos;
                    R = (1-V)/(1+V);
                } else {
                    R = -1.0; 
                }

                hEnh[k]->SetBinContent(i,j,R);
            }
        }
    }

    //global Z scale
    double globalMin = 1e9, globalMax = -1e9;
    for(int k=0;k<3;k++){
        for(int i=1;i<=hEnh[k]->GetNbinsX();i++){
            for(int j=1;j<=hEnh[k]->GetNbinsY();j++){
                double val = hEnh[k]->GetBinContent(i,j);
                if(val < -0.5) continue; // skip underflow bins
                globalMin = std::min(globalMin,val);
                globalMax = std::max(globalMax,val);
            }
        }
    }

    double zMin = 0.9;
    double zMax = std::min(globalMax, 1.2);

    const char* pairTitles[3] = {"High-Mid Pair","High-Low Pair","Mid-Low Pair"};

    for(int k=0;k<3;k++){
        TCanvas *c = new TCanvas(Form("DalitzEnh_%d",k), pairTitles[k], 1800,1600);

        c->SetRightMargin(0.18);

        hEnh[k]->SetTitle(Form("%s;x;y",pairTitles[k]));
        hEnh[k]->GetZaxis()->SetTitle("Enhancement Ratio");
        hEnh[k]->GetZaxis()->SetTitleOffset(1.5);

        //set same Z scale
        hEnh[k]->SetMinimum(zMin);
        hEnh[k]->SetMaximum(zMax);

        //map underflow (-1) to gray
        int nColors = 255;
        double stops[255], red[255], green[255], blue[255];
        for(int i=0;i<nColors;i++){
            stops[i] = i/(double)(nColors-1);
            red[i] = i/(double)(nColors-1);
            green[i] = i/(double)(nColors-1);
            blue[i] = 1.0 - i/(double)(nColors-1);
        }
        TColor::CreateGradientColorTable(nColors, stops, red, green, blue, nColors);

        hEnh[k]->Draw("COLZ");
        gPad->SetFixedAspectRatio();

        //triangle edges
        double vx1=1.0/sqrt(3.0), vy1=0.0;
        double vx2=-1.0/sqrt(3.0), vy2=0.0;
        double vx3=0.0, vy3=1.0;
        TLine edge; edge.SetLineWidth(2); edge.SetLineColor(kBlack);
        edge.DrawLine(vx1,vy1,vx2,vy2);
        edge.DrawLine(vx2,vy2,vx3,vy3);
        edge.DrawLine(vx3,vy3,vx1,vy1);

        // axes from center
        double cx=0.0, cy=1.0/3.0;
        TLine axis; axis.SetLineStyle(2); axis.SetLineWidth(1); axis.SetLineColor(kBlack);
        axis.DrawLine(vx2 / 2.0, 0.5, vx1, vy1);
        axis.DrawLine(vx1 / 2.0, 0.5, vx2, vy2);
        axis.DrawLine(vx3 / 2.0, 0.0, vx3, vy3);

        //vertex labels
        TText text; text.SetTextSize(0.03); text.SetTextAlign(22); text.SetTextColor(kBlack);
        text.DrawText(vx1,vy1-0.05,"T1/T");
        text.DrawText(vx2,vy2-0.05,"T2/T");
        text.DrawText(vx3,vy3+0.05,"T3/T");
        text.DrawText(vx1+0.05,vy1,"1");
        text.DrawText(vx2-0.05,vy2,"1");
        text.DrawText(vx3+0.05,vy3,"1");
        text.DrawText(vx1/2+0.05,0.5,"0");
        text.DrawText(vx2/2-0.05,0.5,"0");
        text.DrawText(vx3/2,-0.05,"0");

        c->SaveAs(Form("Dalitz_pair_%d.png",k));
    }

    std::cout << "Saved 3 Dalitz plots with gray underflow bins\n";
    f->Close();
}