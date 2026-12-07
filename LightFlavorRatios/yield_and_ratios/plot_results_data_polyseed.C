#include "plot_results.C"

void plot_results_data_polyseed()
{
  plot_results("fits_polyseed.root","plots_data_polyseed");
  plot_results("fits_polyseed_pos.root","plots_data_polyseed_pos");
  plot_results("fits_polyseed_neg.root","plots_data_polyseed_neg");
  plot_results("fits_polyseed_MB.root","plots_data_polyseed_MB");
  plot_results("fits_polyseed_MB_pos.root","plots_data_polyseed_MB_pos");
  plot_results("fits_polyseed_MB_neg.root","plots_data_polyseed_MB_neg");
}
