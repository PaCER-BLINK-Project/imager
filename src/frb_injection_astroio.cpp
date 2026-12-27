#include "frb_injection_astroio.hpp"
#include <gpu_macros.hpp>
#include <algorithm>
#include <stdexcept>
#include <iostream>
#include <memory_buffer.hpp>

namespace blink_frb {
std::size_t inject(Visibilities& vis, const Catalogue& catalogue,
                   double ra, double dec, const MemoryBuffer<float>& u,
                   const MemoryBuffer<float>& v, const MemoryBuffer<float>& w,
                   const MemoryBuffer<double>& frequencies, const std::vector<int>& flags) {
    if(catalogue.empty()) return 0;
    if(std::none_of(catalogue.begin(),catalogue.end(),[&](const Event& e){
        return e.observation_id=="*" || e.observation_id==vis.obsInfo.id;
    })) return 0;
    const auto& info=vis.obsInfo;
    if(info.nPolarizations!=2 || !vis.nIntegrationSteps || !vis.nAveragedChannels ||
       !info.nAntennas || !info.nTimesteps || !vis.nFrequencies ||
       info.nFrequencies%vis.nAveragedChannels || info.nTimesteps%vis.nIntegrationSteps ||
       vis.nFrequencies!=info.nFrequencies/vis.nAveragedChannels)
        throw std::invalid_argument("FRB injection requires 4 products and complete time/frequency integrations");
    const std::size_t nb=std::size_t(info.nAntennas)*(std::size_t(info.nAntennas)+1)/2;
    if(!vis || !u || !v || !w || !frequencies || u.size()!=nb || v.size()!=nb || w.size()!=nb ||
       flags.size()!=nb || frequencies.size()<vis.nFrequencies || u.on_gpu() || v.on_gpu() || w.on_gpu() || frequencies.on_gpu() ||
       vis.matrix_size()!=4*nb || static_cast<const MemoryBuffer<std::complex<float>>&>(vis).size()<vis.size())
        throw std::invalid_argument("FRB injection: unexpected AstroIO layout/UVW");
    Geometry g{info.id,static_cast<long double>(info.startTime),info.timeResolution*vis.nIntegrationSteps,
       info.frequencyResolution*vis.nAveragedChannels*1e6,ra,dec,vis.integration_intervals(),
       std::vector<double>(frequencies.data(),frequencies.data()+vis.nFrequencies)};
    const auto plan=make_plan(catalogue,g);
    if(plan.empty()) return 0;
    const bool device=vis.on_gpu();
    if(!device) vis.to_gpu();
    vis.to_gpu();
    MemoryBuffer<float> u_gpu {u};
    MemoryBuffer<float> v_gpu {v};
    MemoryBuffer<float> w_gpu {w};
    MemoryBuffer<int> flags_gpu {flags.size()};
    for(size_t i {0}; i < flags.size(); i++) flags_gpu[i] = flags[i];
    u_gpu.to_gpu();
    v_gpu.to_gpu();
    w_gpu.to_gpu();
    flags_gpu.to_gpu();
    MemoryBuffer<size_t> cells_gpu {plan.size() * 2};
    size_t total_contributions {0u};
    int counter {0};
    for(const auto& [cell, contributions]:plan) {
        cells_gpu[2 * counter] = cell;
        cells_gpu[2 * counter + 1] = total_contributions + contributions.size();
        total_contributions += contributions.size();
        ++counter;
    }
    counter = 0;
    MemoryBuffer<Contribution> all_contributions_gpu {total_contributions};
    for(const auto& [cell, contributions]:plan) {
        if(counter == 0)
            std::memcpy(all_contributions_gpu.data(), contributions.data(), contributions.size() * sizeof(Contribution));
        else {
            std::memcpy(all_contributions_gpu.data() + cells_gpu[2 * (counter - 1) + 1], contributions.data(), contributions.size() * sizeof(Contribution));
        }
        ++counter;
    }
    cells_gpu.to_gpu();
    all_contributions_gpu.to_gpu();
    MemoryBuffer<double> frequencies_hz_gpu {g.frequencies_hz.size()};
    std::memcpy(frequencies_hz_gpu.data(), g.frequencies_hz.data(), sizeof(double) * g.frequencies_hz.size());
    frequencies_hz_gpu.to_gpu();
    //add_slice(ptr,nb,u.data(),v.data(),w.data(),flags.data(),g.frequencies_hz[f],contributions);
    add_slice_gpu<<<220, 128>>>(vis.data(), vis.nFrequencies, cells_gpu.data(), counter,
        nb, u_gpu.data(), v_gpu.data(), w_gpu.data(), flags_gpu.data(), frequencies_hz_gpu.data(), all_contributions_gpu.data(), total_contributions);
    // gpuDeviceSynchronize();
    if(!device) vis.to_cpu();
    //if(device) vis.to_gpu();
    std::clog << "FRB injection: obs=" << info.id << " start_unix=" << info.startTime
              << " coarse_channel=" << info.coarseChannel << " active_cells=" << plan.size() << '\n';
    return plan.size();
}
} // namespace blink_frb
