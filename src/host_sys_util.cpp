#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef PSAPI_VERSION
#define PSAPI_VERSION 2
#endif
#include <windows.h>
#include <psapi.h>
#undef ERROR
#undef Realloc
#undef Free
#elif defined(__APPLE__)
#include <sys/types.h>
#include <sys/sysctl.h>
#include <mach/mach.h>
#else
#include <fstream>
#include <sstream>
#include <string>
#endif

#include <Rcpp.h>
#include <cmath>
#include <cstdint>

using namespace Rcpp;

// Cross-platform native host memory & commit telemetry (zero subprocess spawn)
// Windows: GetPerformanceInfo (PSAPI_VERSION=2 -> kernel32 K32GetPerformanceInfo)
// Linux:   /proc/meminfo (MemTotal, MemAvailable, Committed_AS, CommitLimit)
// macOS:   sysctl(HW_MEMSIZE) + host_statistics64(HOST_VM_INFO64)
// [[Rcpp::export(rng = false)]]
List host_memory_info_cpp() {
  double committed_gb      = NA_REAL;
  double commit_limit_gb   = NA_REAL;
  double physical_total_gb = NA_REAL;
  double physical_avail_gb = NA_REAL;
  bool   available         = false;
  std::string backend      = "unsupported";

  constexpr double kBytesPerGB = 1e9;

#ifdef _WIN32
  PERFORMANCE_INFORMATION pi;
  pi.cb = sizeof(PERFORMANCE_INFORMATION);
  if (GetPerformanceInfo(&pi, sizeof(PERFORMANCE_INFORMATION))) {
    const double ps = static_cast<double>(pi.PageSize);
    committed_gb      = (static_cast<double>(pi.CommitTotal)       * ps) / kBytesPerGB;
    commit_limit_gb   = (static_cast<double>(pi.CommitLimit)       * ps) / kBytesPerGB;
    physical_total_gb = (static_cast<double>(pi.PhysicalTotal)     * ps) / kBytesPerGB;
    physical_avail_gb = (static_cast<double>(pi.PhysicalAvailable) * ps) / kBytesPerGB;
    available = std::isfinite(committed_gb) && std::isfinite(commit_limit_gb);
    backend = "win32_GetPerformanceInfo";
  } else {
    MEMORYSTATUSEX ms;
    ms.dwLength = sizeof(MEMORYSTATUSEX);
    if (GlobalMemoryStatusEx(&ms)) {
      const double tot_pf = static_cast<double>(ms.ullTotalPageFile);
      const double avl_pf = static_cast<double>(ms.ullAvailPageFile);
      committed_gb      = (tot_pf >= avl_pf) ? ((tot_pf - avl_pf) / kBytesPerGB) : NA_REAL;
      commit_limit_gb   = tot_pf / kBytesPerGB;
      physical_total_gb = static_cast<double>(ms.ullTotalPhys) / kBytesPerGB;
      physical_avail_gb = static_cast<double>(ms.ullAvailPhys) / kBytesPerGB;
      available = std::isfinite(committed_gb) && std::isfinite(commit_limit_gb);
      backend = "win32_GlobalMemoryStatusEx";
    }
  }
#elif defined(__APPLE__)
  uint64_t mem_tot = 0;
  size_t len = sizeof(mem_tot);
  int mib[2] = {CTL_HW, HW_MEMSIZE};
  if (sysctl(mib, 2, &mem_tot, &len, nullptr, 0) == 0 && mem_tot > 0) {
    physical_total_gb = static_cast<double>(mem_tot) / kBytesPerGB;
    commit_limit_gb   = physical_total_gb;
    vm_size_t page_size = 4096;
    host_page_size(mach_host_self(), &page_size);
    vm_statistics64_data_t vm_stat;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    if (host_statistics64(mach_host_self(), HOST_VM_INFO64,
                          reinterpret_cast<host_info64_t>(&vm_stat), &count) == KERN_SUCCESS) {
      const double ps = static_cast<double>(page_size);
      const double avail_bytes = (static_cast<double>(vm_stat.free_count) +
                                  static_cast<double>(vm_stat.inactive_count) +
                                  static_cast<double>(vm_stat.speculative_count)) * ps;
      const double used_bytes  = (static_cast<double>(vm_stat.active_count) +
                                  static_cast<double>(vm_stat.wire_count) +
                                  static_cast<double>(vm_stat.compressor_page_count)) * ps;
      physical_avail_gb = avail_bytes / kBytesPerGB;
      committed_gb      = used_bytes / kBytesPerGB;
      available = std::isfinite(committed_gb);
      backend = "darwin_sysctl_vm_stat";
    }
  }
#else
  std::ifstream ifs("/proc/meminfo");
  if (ifs.is_open()) {
    std::string line;
    double mem_total_kb = NA_REAL;
    double mem_avail_kb = NA_REAL;
    double comm_as_kb   = NA_REAL;
    double comm_lim_kb  = NA_REAL;
    while (std::getline(ifs, line)) {
      std::istringstream iss(line);
      std::string key;
      double val_kb = 0.0;
      if (!(iss >> key >> val_kb)) continue;
      if (key == "MemTotal:")          mem_total_kb = val_kb;
      else if (key == "MemAvailable:") mem_avail_kb = val_kb;
      else if (key == "Committed_AS:") comm_as_kb   = val_kb;
      else if (key == "CommitLimit:")  comm_lim_kb  = val_kb;
    }
    constexpr double kKbToGB = 1024.0 / kBytesPerGB;
    if (std::isfinite(mem_total_kb)) physical_total_gb = mem_total_kb * kKbToGB;
    if (std::isfinite(mem_avail_kb)) physical_avail_gb = mem_avail_kb * kKbToGB;
    if (std::isfinite(comm_as_kb))   committed_gb      = comm_as_kb   * kKbToGB;
    if (std::isfinite(comm_lim_kb))  commit_limit_gb   = comm_lim_kb  * kKbToGB;
    else if (std::isfinite(physical_total_gb)) commit_limit_gb = physical_total_gb;
    if (!std::isfinite(committed_gb) && std::isfinite(physical_total_gb) && std::isfinite(physical_avail_gb)) {
      committed_gb = std::max(0.0, physical_total_gb - physical_avail_gb);
    }
    available = std::isfinite(committed_gb) && std::isfinite(commit_limit_gb);
    backend = "linux_proc_meminfo";
  }
#endif

  return List::create(
    Named("available")         = available,
    Named("committed_gb")      = committed_gb,
    Named("commit_limit_gb")   = commit_limit_gb,
    Named("physical_total_gb") = physical_total_gb,
    Named("physical_avail_gb") = physical_avail_gb,
    Named("backend")           = backend
  );
}
