#ifndef ETARAPIDITYCONVERSION_H
#define ETARAPIDITYCONVERSION_H

#include <TDatabasePDG.h>

// max rapidity cut that allows for unbiased measurement of all candidates with |eta|<max_eta and pT>min_pT
// this is determined by the width of the interval at minimum pT, since that maximizes the difference between eta and rapidity
double max_rapidity_from_eta(double max_eta, double min_pT, int pdgid)
{
  double mass = TDatabasePDG::Instance()->GetParticle(pdgid)->Mass();
  
  double max_rapidity = log((sqrt(pow(mass,2) + pow(min_pT*cosh(max_eta),2)) + min_pT*sinh(max_eta))/sqrt(pow(mass,2) + pow(min_pT,2)));

  return max_rapidity;
}

// max eta cut that allows for unbiased measurement of all candidates with |y|<max_rapidity and pT>min_pT
double max_eta_from_rapidity(double max_rapidity, double min_pT, int pdgid)
{
  double mass = TDatabasePDG::Instance()->GetParticle(pdgid)->Mass();

  double mT = sqrt(pow(mass,2) + pow(min_pT,2));
  double max_pz = mT*sinh(max_rapidity);
  double max_p_at_min_pT = sqrt(pow(min_pT,2) + pow(max_pz,2));
  double max_eta = 0.5*log((max_p_at_min_pT + max_pz)/(max_p_at_min_pT - max_pz));

  return max_eta;
}

void scale_by_rapidity_interval(TGraphAsymmErrors* g, int pdgid, double max_eta)
{
  for(int i=0; i<g->GetN(); i++)
  {
    double min_pT = g->GetPointX(i) - g->GetErrorXlow(i);
    double max_rapidity = max_rapidity_from_eta(max_eta,min_pT,pdgid);
    g->SetPointY(i,g->GetPointY(i)/(2.*max_rapidity));
    g->SetPointEYlow(i,g->GetErrorYlow(i)/(2.*max_rapidity));
    g->SetPointEYhigh(i,g->GetErrorYhigh(i)/(2.*max_rapidity));
  }
}

#endif
