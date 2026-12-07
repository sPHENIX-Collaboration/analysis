#ifndef PLOT_UTIL_H
#define PLOT_UTIL_H

TGraphAsymmErrors* x_shifted_copy(TGraphAsymmErrors* g, double xshift)
{
  TGraphAsymmErrors* gclone = (TGraphAsymmErrors*)g->Clone((std::string(g->GetName())+"_shift"+std::to_string(xshift)).c_str());
  for(int i=0;i<gclone->GetN();i++)
  {
    gclone->SetPointX(i,gclone->GetPointX(i)+xshift);
  }
  return gclone;
}

TGraphMultiErrors* x_shifted_copy(TGraphMultiErrors* g, double xshift)
{
  TGraphMultiErrors* gclone = (TGraphMultiErrors*)g->Clone((std::string(g->GetName())+"_shift"+std::to_string(xshift)).c_str());
  for(int i=0;i<gclone->GetN();i++)
  {
    gclone->SetPointX(i,gclone->GetPointX(i)+xshift);
  }
  return gclone;
}

int get_closest_point_to_X(double x, TGraphAsymmErrors* g)
{
  int closest_point = -1;
  double closest_dist = DBL_MAX;
  for(int i=0;i<g->GetN();i++)
  {
    if(fabs(g->GetPointX(i)-x)<closest_dist)
    {
      closest_point = i;
      closest_dist = fabs(g->GetPointX(i)-x);
    }
  }
  return closest_point;
}

// max extent of TGraphAsymmErrors on plot, including Y error bars
double get_max_y_value(TGraphAsymmErrors* g)
{
  double max_y = -DBL_MAX;
  for(int i=0;i<g->GetN();i++)
  {
    double top_yerrbar = g->GetPointY(i)+g->GetErrorYhigh(i);
    if(top_yerrbar>max_y)
    {
      max_y = top_yerrbar;
    }
  }
  return max_y;
}

double get_max_y_value(TGraphMultiErrors* g)
{
  double max_y = -DBL_MAX;
  for(int i=0;i<g->GetN();i++)
  {
    double max_err = -DBL_MAX;
    for(int ierr=0;ierr<g->GetNYErrors();ierr++)
    {
      max_err = std::max(max_err,g->GetErrorYhigh(i,ierr));
    }
    max_y = std::max(max_y,g->GetPointY(i)+max_err);
  }
  return max_y;
}

void format_graphs(std::vector<TGraphAsymmErrors*>& graphs, std::vector<int> colors, std::vector<int> styles, std::string xaxis_title="p_T [GeV/c]", std::string yaxis_title="(#Lambda+#bar{#Lambda}/2K_{S}^{0}", float xaxis_buffer=1.1, float yaxis_buffer=1.3, float base_markersize = 0.7)
{
  double xmax = 0.;
  double ymax = 0.;

  double lowest_xmin = DBL_MAX;

  for(int i=0; i<graphs.size(); i++)
  {
    TGraphAsymmErrors* g = graphs[i];
    xmax = std::max(xmax,xaxis_buffer*g->GetPointX(g->GetN()-1) + g->GetErrorXlow(g->GetN()-1));
    ymax = std::max(ymax,yaxis_buffer*get_max_y_value(g));
    lowest_xmin = std::min(lowest_xmin,g->GetPointX(0) - g->GetErrorXlow(0));
    g->SetMarkerStyle(styles[i]);
    g->SetMarkerSize(base_markersize);
    if(styles[i]==kFullStar || styles[i]==kOpenStar || styles[i]==kOpenDiamond || styles[i] == kFullDiamond)
    {
      g->SetMarkerSize(1.8*base_markersize);
    }
    if(styles[i]==kOpenSquare || styles[i]==kFullSquare)
    {
      g->SetMarkerSize(0.9*base_markersize);
    }
    g->SetLineColor(colors[i]);
    g->SetMarkerColor(colors[i]);
  }
  std::cout << "xmax " << xmax << " ymax " << ymax << std::endl;
  for(int i=0; i<graphs.size(); i++)
  {
    graphs[i]->GetXaxis()->SetLimits(std::min(0.,lowest_xmin),xmax);
    graphs[i]->SetMinimum(0.);
    graphs[i]->SetMaximum(ymax);
    graphs[i]->GetYaxis()->SetLimits(0.,ymax);
  }

  graphs[0]->SetTitle((";"+xaxis_title+";"+yaxis_title).c_str());
}

void format_graphs(std::vector<TGraphAsymmErrors*>& graphs, const std::map<TGraphAsymmErrors*,EColor>& color_map)
{
  double xmax = 0.;
  double ymax = 0.;
  for(int i=0; i<graphs.size(); i++)
  {
    TGraphAsymmErrors* g = graphs[i];
    xmax = std::max(xmax,1.3*g->GetPointX(g->GetN()-1)+g->GetErrorXlow(g->GetN()-1));
    ymax = std::max(ymax,1.1*get_max_y_value(g));
    g->SetMarkerStyle(kFullCircle);
    g->SetLineColor(color_map.at(graphs[i]));
    g->SetMarkerColor(color_map.at(graphs[i]));
  }
  std::cout << "xmax " << xmax << " ymax " << ymax << std::endl;
  for(int i=0; i<1; i++)
  {
    graphs[i]->GetXaxis()->SetLimits(0.,xmax);
    graphs[i]->SetMinimum(0.);
    graphs[i]->SetMaximum(ymax);
    graphs[i]->GetYaxis()->SetLimits(0.,ymax);
  }
}

void draw_all(std::vector<TGraphAsymmErrors*>& graphs)
{
  for(int i=0;i<graphs.size();i++)
  {
    TGraphAsymmErrors* g_clone = (TGraphAsymmErrors*)graphs[i]->Clone();

    std::string option;
    if(i==0) option = "AP";
    else option = "P SAME";
    g_clone->Draw(option.c_str());
  }
}

TLegend* build_legend_nodraw(std::vector<TGraphAsymmErrors*>& graphs, std::vector<std::string>& legend_entries, float xmin=0.45, float ymin=0.6, float xmax=0.9, float ymax=0.9, int ncolumns=1, float legend_text_size = 0.04)
{
  TLegend* l = new TLegend(xmin,ymin,xmax,ymax);
  l->SetNColumns(ncolumns);
  for(int i=0;i<graphs.size();i++)
  {
    l->AddEntry(graphs[i],legend_entries[i].c_str(),"PE");
  }
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetMargin(0.1);
  l->SetTextSize(legend_text_size);
  return l;
}

void build_legend(std::vector<TGraphAsymmErrors*>& graphs, std::vector<std::string>& legend_entries, float xmin=0.45, float ymin=0.6, float xmax=0.9, float ymax=0.9, int ncolumns=1, float legend_text_size = 0.04)
{
  TLegend* l = build_legend_nodraw(graphs,legend_entries,xmin,ymin,xmax,ymax,ncolumns,legend_text_size);
  l->Draw("n");
}

void scale_graph_y(TGraphAsymmErrors* g, double scale)
{
  for(int i=0;i<g->GetN();i++)
  {
    g->SetPointY(i,scale*g->GetPointY(i));
    g->SetPointEYlow(i,scale*g->GetErrorYlow(i));
    g->SetPointEYhigh(i,scale*g->GetErrorYhigh(i));
  }
}

TGraphAsymmErrors* x_cropped_copy(TGraphAsymmErrors* g, double xmin, double xmax)
{
  std::vector<double> x;
  std::vector<double> xerrlo;
  std::vector<double> xerrhi;
  std::vector<double> y;
  std::vector<double> yerrlo;
  std::vector<double> yerrhi;

  for(int i=0;i<g->GetN();i++)
  {
    if(g->GetPointX(i)>xmin && g->GetPointX(i)<xmax)
    {
      x.push_back(g->GetPointX(i));
      xerrlo.push_back(g->GetErrorXlow(i));
      xerrhi.push_back(g->GetErrorXhigh(i));
      y.push_back(g->GetPointY(i));
      yerrlo.push_back(g->GetErrorYlow(i));
      yerrhi.push_back(g->GetErrorYhigh(i));
    }
  }

  TGraphAsymmErrors* g_cropped = new TGraphAsymmErrors(x.size(),x.data(),y.data(),xerrlo.data(),xerrhi.data(),yerrlo.data(),yerrhi.data());
  return g_cropped;
}
/*
TGraphMultiErrors* absolute_value_averaged_copy(TGraphMultiErrors* g)
{
  // assumes that the bins are symmetric about zero on the x-axis
  // if the number of bins is odd, then the center bin becomes asymmetric (central value 0, xerr low 0, xerr high binwidth/2)
  int nbins = g->GetN();
  int firstbin;
  if(nbins % 2 == 0)
  {
    firstbin = nbins/2-1;
  }
  else
  {
    firstbin = nbins/2;
  }
  
  std::vector<double> x;
  std::vector<double> xerrlo;
  std::vector<double> xerrhi;
  std::vector<double> y;
  std::vector<double> ystatlo;
  std::vector<double> ystathi;
  std::vector<double> ysyslo;
  std::vector<double> ysyshi;

  for(int i=firstbin; i<nbins; i++)
  {
    x.push_back(g->GetPointX(i));
    if(i==firstbin)
    {
      xerrlo.push_back(0.);
    }
    else
    {
      xerrlo.push_back(g->GetXErrorLow(i));
    }
    xerrhi.push_back(g->GetXErrorHigh(i));

    int reflected_bin = firstbin - (i - firstbin);
    if(i==firstbin)
    {
      y.push_back(g->GetPointY(i));
      ystatlo.push_back(g->GetErrorYLow(i,0));
      ystathi.push_back(g->GetErrorYHigh(i,0));
      ysyslo.push_back(g->GetErrorYLow(i,1));
      ysyshi.push_back(g->GetErrorYHigh(i,1));
    }
    else
    {
      double y_avg = 0.5*(g->GetPointY(i)+g->GetPointY(reflected_bin));
      double ystatlo_avg = 0.5*sqrt(pow(g->GetErrorYLow(i,0),2)+pow(g->GetErrorYLow(reflected_bin,0),2));
      double ystathi_avg = 0.5*sqrt(pow(g->GetErrorYHigh(i,0),2)+pow(g->GetErrorYHigh(reflected_bin,0),2));
      double ysyslo_avg = 0.5*sqrt(pow(g->GetErrorYLow(i,1),2)+pow(g->GetErrorYLow(reflected_bin,1),2));
      double ysyshi_avg = 0.5*sqrt(pow(g->GetErrorYHigh(i,1),2)+pow(g->GetErrorYHigh(reflected_bin,1),2));

      y.push_back(y_avg);
      ystatlo.push_back(ystatlo_avg);
      ystathi.push_back(ystathi_avg);
      ysyslo.push_back(ysyslo_avg);
      ysyshi.push_back(ysyshi_avg);
    }
  }

}
*/
TGraphAsymmErrors* mirrored_copy(TGraphAsymmErrors* g)
{
  std::vector<double> x;
  std::vector<double> xerrlo;
  std::vector<double> xerrhi;
  std::vector<double> y;
  std::vector<double> yerrlo;
  std::vector<double> yerrhi;

  for(int i=g->GetN()-1;i>0;i--)
  {
    x.push_back(-1.*g->GetPointX(i));
    xerrlo.push_back(g->GetErrorXhigh(i));
    xerrhi.push_back(g->GetErrorXlow(i));
    y.push_back(g->GetPointY(i));
    yerrlo.push_back(g->GetErrorYlow(i));
    yerrhi.push_back(g->GetErrorYhigh(i));
  }

  if(g->GetPointX(0)<1e-6)
  {
    x.push_back(g->GetPointX(0));
    xerrlo.push_back(g->GetErrorXhigh(0));
    xerrhi.push_back(g->GetErrorXhigh(0));
    y.push_back(g->GetPointY(0));
    yerrlo.push_back(g->GetErrorYlow(0));
    yerrhi.push_back(g->GetErrorYhigh(0));
  }
  else
  {
    x.push_back(-1.*g->GetPointX(0));
    xerrlo.push_back(g->GetErrorXhigh(0));
    xerrhi.push_back(g->GetErrorXlow(0));
    y.push_back(g->GetPointY(0));
    yerrlo.push_back(g->GetErrorYlow(0));
    yerrhi.push_back(g->GetErrorYhigh(0));

    x.push_back(g->GetPointX(0));
    xerrlo.push_back(g->GetErrorXlow(0));
    xerrhi.push_back(g->GetErrorXhigh(0));
    y.push_back(g->GetPointY(0));
    yerrlo.push_back(g->GetErrorYlow(0));
    yerrhi.push_back(g->GetErrorYhigh(0));
  }

  for(int i=1;i<g->GetN();i++)
  {
    x.push_back(g->GetPointX(i));
    xerrlo.push_back(g->GetErrorXlow(i));
    xerrhi.push_back(g->GetErrorXhigh(i));
    y.push_back(g->GetPointY(i));
    yerrlo.push_back(g->GetErrorYlow(i));
    yerrhi.push_back(g->GetErrorYhigh(i));
  }

  TGraphAsymmErrors* g_mirrored = new TGraphAsymmErrors(x.size(),x.data(),y.data(),xerrlo.data(),xerrhi.data(),yerrlo.data(),yerrhi.data());
  return g_mirrored;
}

#endif
