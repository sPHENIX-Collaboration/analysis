#ifndef H_DATA_LUMI_ESTIMATE
#define H_DATA_LUMI_ESTIMATE

const int crossings_per_frame = 350;
const double crossing_length = 106e-9;

// source: https://arxiv.org/pdf/2308.03169
double expected_value_roll_with_disadvantage(unsigned long long n_rolls, unsigned long long n_sides)
{
  double sum_over_sides = 0;
  for(unsigned long long i=1;i<=n_sides-1;i++)
  {
    sum_over_sides += pow((double)i/n_sides,(double)n_rolls);
  }
  return 1. + sum_over_sides;
}

double lowest_overlapping_crossing(double triggers_per_frame)
{
  double avg_xlowest = 0.;

  // treat "zero overlapping crossings" case separately
  avg_xlowest += TMath::Poisson(0,triggers_per_frame)*(crossings_per_frame-1);

  std::cout << "i 0 p " << TMath::Poisson(0,triggers_per_frame) << " exp " << crossings_per_frame-1 << " avg " << avg_xlowest << std::endl;

  for(int i=1;i<crossings_per_frame;i++)
  {
    double p_i = TMath::Poisson(i,triggers_per_frame);
    if(p_i<1e-100) continue;
    double exp_roll_i = expected_value_roll_with_disadvantage(i,crossings_per_frame-1);
    std::cout << "i " << i << " p " << p_i << " exp " << exp_roll_i << " avg " << p_i*exp_roll_i << std::endl;
    avg_xlowest += p_i*exp_roll_i;
    std::cout << "total " << avg_xlowest << std::endl;
  }

  return avg_xlowest;
}

double get_lumi_estimate(double MBD_rate, int MBD_scaledown, int n_readout_frames)
{
  std::cout << "MBD rate " << MBD_rate << " scaledown " << MBD_scaledown << " n_frames " << n_readout_frames << std::endl;

  double collisions_per_crossing = MBD_rate*crossing_length;
  double collisions_per_frame = collisions_per_crossing*crossings_per_frame;
  double triggers_per_frame = collisions_per_frame/(MBD_scaledown+1);

  std::cout << collisions_per_crossing << " collisions/crossing, " << collisions_per_frame << " collisions/frame, " << triggers_per_frame << " triggers/frame" << std::endl;

  double expected_overlap_crossing = lowest_overlapping_crossing(triggers_per_frame);
  double lumi = collisions_per_crossing*(expected_overlap_crossing-1.)*n_readout_frames;

  std::cout << "expected next trigger crossing: " << expected_overlap_crossing << std::endl;
  std::cout << "lumi: " << lumi << std::endl;

  return lumi;
}

#endif
