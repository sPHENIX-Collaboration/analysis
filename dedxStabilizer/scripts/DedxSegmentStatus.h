// DedxSegmentStatus.h (2026-12-16): pre-check for a Collect job - drop input segments without a dE/dx calibration.
//
// Reads the segment status file of the observer prepass (dedxobs/makeDedxTable.C -> dedxStatus_<tag>.txt:
// "run segLo segHi status", segHi -1 = open end, status 0 = ok; "# tag <tag>" header). The lists from
// dedx_filter_chunks.sh already leave flagged segments out; this is the safety net for lists made without it or a
// status file from another production. Never a fallback: a segment that is flagged, or whose run is not in the file,
// is dropped and logged as "DEDXSKIP run seg status".
//
// In the Collect macro, right after the input file list is read (before run/segment labels are derived):
//   #include "DedxSegmentStatus.h"
//   if (!dedxStatusFile.empty()) {
//     tracksDsts = DedxSegmentStatus::filter(tracksDsts, dedxStatusFile);
//     if (tracksDsts.empty()) { std::cout << "DEDXSKIP: no calibrated segment in this job - nothing to do" << std::endl; gSystem->Exit(0); }
//   }
// Run and segment are taken from the DST file name (...-<run>-<segment>.root).

#ifndef DEDXSEGMENTSTATUS_H
#define DEDXSEGMENTSTATUS_H

#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

namespace DedxSegmentStatus
{
  struct Range
  {
    int lo, hi, status;  // hi < 0: open end
  };

  struct Table
  {
    std::string tag;
    std::map<int, std::vector<Range>> runs;

    bool load(const std::string &file)
    {
      std::ifstream in(file);
      if (!in)
      {
        std::cout << "DedxSegmentStatus: cannot open " << file << std::endl;
        return false;
      }
      for (std::string l; std::getline(in, l);)
      {
        if (l.empty()) continue;
        std::istringstream is(l);
        if (l[0] == '#')
        {
          std::string hash, key, val;
          if (is >> hash >> key >> val && key == "tag") tag = val;
          continue;
        }
        int run;
        Range r;
        if (is >> run >> r.lo >> r.hi >> r.status) runs[run].push_back(r);
      }
      return !tag.empty() && !runs.empty();
    }

    // status of (run, segment): 0 ok, >0 flag from the table, -1 run not in the table
    int status(int run, int seg) const
    {
      auto it = runs.find(run);
      if (it == runs.end()) return -1;
      for (const auto &r : it->second)
        if (seg >= r.lo && (r.hi < 0 || seg <= r.hi)) return r.status;
      return -1;
    }
  };

  // run and segment from "...-<run>-<segment>.root"
  inline bool runSegment(const std::string &path, int &run, int &seg)
  {
    static const std::regex re(".*-([0-9]+)-([0-9]+)\\.root$");
    std::smatch m;
    if (!std::regex_match(path, m, re)) return false;
    run = std::stoi(m[1]);
    seg = std::stoi(m[2]);
    return true;
  }

  // keep the files whose (run, segment) is ok; log every dropped one. A tag mismatch drops everything (loud).
  inline std::vector<std::string> filter(const std::vector<std::string> &files, const std::string &statusFile)
  {
    Table t;
    if (!t.load(statusFile))
    {
      std::cout << "DEDXSKIP: status file " << statusFile << " unreadable or empty - no segment processed" << std::endl;
      return {};
    }
    std::vector<std::string> kept;
    for (const auto &f : files)
    {
      int run = -1, seg = -1;
      if (f.find(t.tag) == std::string::npos)
      {
        std::cout << "DEDXSKIP " << f << ": not production " << t.tag << " of the status file" << std::endl;
        continue;
      }
      if (!runSegment(f, run, seg))
      {
        std::cout << "DEDXSKIP " << f << ": no run/segment in the file name" << std::endl;
        continue;
      }
      const int st = t.status(run, seg);
      if (st == 0)
        kept.push_back(f);
      else
        std::cout << "DEDXSKIP run " << run << " seg " << seg << " status " << st << (st < 0 ? " (no calibration)" : "") << std::endl;
    }
    std::cout << "DedxSegmentStatus (" << t.tag << "): " << kept.size() << " of " << files.size() << " input segments calibrated" << std::endl;
    return kept;
  }
}  // namespace DedxSegmentStatus

#endif
