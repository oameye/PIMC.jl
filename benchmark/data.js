window.BENCHMARK_DATA = {
  "lastUpdate": 1796294300206,
  "repoUrl": "https://github.com/oameye/PIMC.jl",
  "entries": {
    "PIMC.jl benchmarks": [
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "eb8927630daa73853918f3666319dfecd71a340a",
          "message": "Merge pull request #20 from oameye/benchmark-tracking\n\nBenchmark history of main on gh-pages",
          "timestamp": "2026-12-02T13:43:50+01:00",
          "tree_id": "98d564ebb626db6465d4797fccdf65bef36a8da1",
          "url": "https://github.com/oameye/PIMC.jl/commit/eb8927630daa73853918f3666319dfecd71a340a"
        },
        "date": 1796215634300,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1237.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 314.38271604938274,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":243,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 73.28,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":975,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 24.68574297188755,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.704,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 47.65182186234818,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 279.12280701754383,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":285,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 6542,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 51.21421319796954,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 18839,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 181.86569343065693,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":685,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4107.714285714285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 135.60689655172413,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":870,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 41.354187689202824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 696.4897959183673,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":147,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 4326.428571428572,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 185.33138686131386,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":685,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 916.9705882352941,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":34,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 26.814070351758794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 20.110330992978938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 38.01008064516129,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 17.771543086172343,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 19.938816449348042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 156.26125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":800,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 50.248226950354606,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 99530,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 17183714,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 448907,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 53322500,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 326863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 177037,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 901649,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 347013,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 5978763,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 192591,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 2125243,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 437670,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 169355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 377138,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2593940,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 109325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 787407,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 82444,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 703741,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 693.5302013422819,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":149,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 9814,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 2533.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 766616,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 4267173,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1474653,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 20674143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 74683815,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2446097,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 7313145,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4137177,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 11928392,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 851254,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1693353,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1687505651,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 109840982,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 109395260,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2552.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 104057,
            "unit": "ns",
            "extra": "gctime=0\nmemory=75760\nallocs=84\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1806.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1882.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2489.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 10627388,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 236677,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 13239537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 411470,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 194833,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 474816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "efc99c221764aa9fa3d4729648aa4d3131ca02b3",
          "message": "Merge pull request #21 from oameye/package-backed-gates\n\nKeep only package-backed gates; shorten AGENTS.md",
          "timestamp": "2026-12-02T14:18:09+01:00",
          "tree_id": "21fe0f4ba715d389fd2f7b285ddef8e9663eb105",
          "url": "https://github.com/oameye/PIMC.jl/commit/efc99c221764aa9fa3d4729648aa4d3131ca02b3"
        },
        "date": 1796217699454,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1475.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 374.05882352941177,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":204,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 87.43139293139293,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":962,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 28.491457286432162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.311,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.742,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 51.43306288032454,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 418.0603015075377,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 10229,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 70.63720452209661,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":973,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 26932,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 238.49400479616307,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":417,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5174.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 158.33163265306123,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":784,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 51.90964467005076,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 826.5897435897435,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":78,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 4751.285714285715,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 151.95191122071517,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":811,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 927.741935483871,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":31,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 27.54070351758794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 22.555220883534137,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 44.07070707070707,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 19.268806419257775,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 23.115461847389557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 187.78819969742813,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":661,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 59.0081466395112,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 113444,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 20574355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 251577,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 45865638,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 332753,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 211437,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1139594,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 413452,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 7472170,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 253862,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 2458698,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 554717,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 212984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 461476,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3535510,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 126938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 793811,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 92049,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 862798,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 827.0519480519481,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":77,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 11712,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 2997.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 988121,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5470909,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1983504,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 28563275,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 83426091,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 3043511,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 8716345,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 5167098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 14829753,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1092517,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2117432,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2165996361,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 139033680,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 139582611,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2669.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 120786,
            "unit": "ns",
            "extra": "gctime=0\nmemory=75760\nallocs=84\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2070.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1987.111111111111,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2887.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 13573751,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 333257,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 10655732,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 530420,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 256877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 683011,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "92e63ad4a2e93d2da8322d4c5a49eb0dfe928829",
          "message": "Merge pull request #24 from oameye/dependabot/julia/benchmark/Dates-1.11\n\nUpdate Dates requirement to 1.11 in /benchmark",
          "timestamp": "2026-12-02T14:39:29+01:00",
          "tree_id": "5b7bdb5d196dd3ad653799a38f3b0760aec5390b",
          "url": "https://github.com/oameye/PIMC.jl/commit/92e63ad4a2e93d2da8322d4c5a49eb0dfe928829"
        },
        "date": 1796218975850,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1661.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 426.9849246231156,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 93.95706806282722,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":955,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 30.379275653923543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.785,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 5.86,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 53.3492385786802,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 392.94,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":200,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 9317,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 71.05749486652978,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":974,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 25037,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 251.49447513812154,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":362,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5168,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 200.80693069306932,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":606,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 56.59044715447155,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":984,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 1019.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 8977,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 332.3495575221239,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":226,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 1872.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 29.148893360160965,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 21.344032096288867,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 46.63663967611336,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 17.96690070210632,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 21.52457372116349,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 203.38275862068966,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":580,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 58.24821973550356,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":983,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 141717,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 21409106,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 175139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 46450144,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 389923,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 209655,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1267023,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 517554,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 8024172,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 263775,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 2778338,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 664258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 247455,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 556876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3544520,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 140655,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 892425,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 101531,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 1067258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 1025.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 14096,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 3691.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1057456,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5457162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1911986,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 28066295,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 82722590,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 3152694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 8646599,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 5492666,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 15690190,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1201958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2302816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2293949581,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 147165470,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 147145953,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2687.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 126689,
            "unit": "ns",
            "extra": "gctime=0\nmemory=75760\nallocs=84\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1919.111111111111,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1851.3333333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2758.4444444444443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 13853893,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 328157,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 11022705,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 576595,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 252305,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 729543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "f2883ba8b6d156d18de7a61938f7099c003f52f1",
          "message": "L is the box length: the box is [-L/2, L/2) (#29)\n\nL was the half-width, so the volume was (2L)^dim. Every box length in tests,\nworkloads, examples and benchmarks is doubled, which leaves the physics and the\ngolden chains unchanged. initial_extent stays a half-extent and is at most L/2;\nthe default rmax of PairDistance is L/2.",
          "timestamp": "2026-12-02T15:01:13+01:00",
          "tree_id": "4f88420566cf6c99d2a88771d1005cf8be55c288",
          "url": "https://github.com/oameye/PIMC.jl/commit/f2883ba8b6d156d18de7a61938f7099c003f52f1"
        },
        "date": 1796220247268,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1233.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 312.4190871369295,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":241,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 72.05532786885246,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":976,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 24.816265060240966,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.785,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 47.11538461538461,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 279.80479452054794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":292,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 6573.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 52.106490872210955,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 4333.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 188.84604316546762,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":695,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 915.2058823529412,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":34,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 26.683417085427134,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/defaults_N3_M12",
            "value": 23.304914744232697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 20.150451354062188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 37.03125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 18.645290581162325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 20.140421263791374,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 18788,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/defaults_N3_M12",
            "value": 318.27542372881356,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":236,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 181.94057971014493,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":690,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4107.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 135.45632183908046,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":870,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 41.55600403632694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 692.8287671232877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":146,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/defaults_N3_M12",
            "value": 320.4420600858369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":233,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 156.3225,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":800,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 50.2887537993921,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 118188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 18676991,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 540805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 121834,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 44747185,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 326692,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 178319,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 980686,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 345009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2657770,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 94763,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 105609,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 668367,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 85579,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 6008535,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 551300,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 189406,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 2094032,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 433392,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 168354,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 371450,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 711591,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 690.3691275167786,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":149,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 9815,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 2508.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 767425,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 4296287,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1466357,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 20622388,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 74703749,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2443739,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 7232990,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4176196,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 11875145,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 847125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1685547,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1680844945,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 109472322,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 109350369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 1831.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=9376\nallocs=79\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2412.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 98208,
            "unit": "ns",
            "extra": "gctime=0\nmemory=75872\nallocs=86\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1575.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1512.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2539.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 10618474,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/defaults_N3_M12",
            "value": 553753,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 235825,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 11153317,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 436967,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 199340,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 473172,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "da17ff80e347ce8888b3be78b06a8cb8c71ece86",
          "message": "Sum inversion-symmetric optical lattices over half the beams (#41)\n\n* Sum inversion-symmetric optical lattices over half the beams\n\nA lattice with a beam at -k for every k has Σ exp(i k·x) = 2 Σ cos(k·x) over one\nbeam of each pair. The constructor detects the pairing and stores the half set;\nother beam sets keep the full sum. The golden chains are unchanged.\n\n* Optical lattice: pair beams to within rounding, copy wave vectors, cover both branches\n\nBeams count as opposite when their wave vectors sum to within eight units in the\nlast place, not 1e-12, so a merely approximate pair is summed in full. The\nconstructor copies its vectors. PIMC.inversion_symmetric reports which branch a\nlattice takes, and the tests assert it. The full-sum branch is back in the\nallocation gate, the interface test and the kernel benchmarks.",
          "timestamp": "2026-12-02T16:25:10+01:00",
          "tree_id": "5510105f050b90f5143ffa75e05ee7e0485e8dc8",
          "url": "https://github.com/oameye/PIMC.jl/commit/da17ff80e347ce8888b3be78b06a8cb8c71ece86"
        },
        "date": 1796225336638,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1670.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 424.3065326633166,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 94.87316561844864,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":954,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 30.388329979879277,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 3.095,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 24.58433734939759,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 53.481218274111676,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.8979797979798,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 394.56716417910445,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":201,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 9307,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 73.0895061728395,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":972,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 9187,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 335.5810810810811,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":222,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 1956.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 28.515577889447236,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/defaults_N3_M12",
            "value": 18.891675025075227,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 21.163490471414242,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 46.58502024291498,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 17.638276553106213,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 21.48445336008024,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 24686,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/defaults_N3_M12",
            "value": 464.64285714285717,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 250.95663956639567,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":369,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5111.166666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 199.43025210084033,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":595,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 57.58494404883011,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":983,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 1018.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/defaults_N3_M12",
            "value": 429.8994974874372,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 204.7175438596491,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":570,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 60.80549898167006,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 159708,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 20423213,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 656916,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 176279,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 43771671,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 386141,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 208238,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1205870,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 507888,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3359063,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 218328,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 148758,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 744720,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 99846,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 7662157,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 851941,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 259314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1848642,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 679258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 222956,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 551680,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 936699,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 1023.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 14136,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 3675.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1062413,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5498008,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1921098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 28151096,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 82810720,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 3167443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 8717976,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 5608443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 15752948,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1172760,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2295126,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2292829912,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 147384395,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 147335306,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2209.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=9376\nallocs=79\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2879.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 79648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=76176\nallocs=94\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1965.888888888889,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1737.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2968.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 13775645,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/defaults_N3_M12",
            "value": 764659,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 327331,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 10178618,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 576897,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 246670,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 750551,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "b1b8c4023cbce225f19035071ad2e822d3aeca40",
          "message": "Fix: bridges over periodic images; exact ideal-boson tests (#50)\n\n* Sample bridges over the periodic images of their end point; exact ideal-boson tests\n\nPhysics fix. A bridge between two fixed beads was built to the nearest image of\nits end point only, and the multi-link propagators of Permute, the worm Swap and\nopen/close used the nearest image too. A segment that winds around the box could\nbe replaced but never proposed, which biased the chain against winding and long\npermutation cycles in a box comparable to the thermal wavelength: four free\nbosons at L = 4, β = 1 gave an exchange fraction of 0.418(2) against the exact\n0.426. levy_bridge! now draws the image with its exact weight and the propagators\nsum over images (derivations §1, §3). Boxes much larger than the paths run the\nsame arithmetic as before.\n\nNew exact finite-M tests: three and four ideal bosons in the trap (energy,\nexchange fraction, cycle-length fractions) with the default canonical and worm\nmove sets, free bosons on the torus, one particle on a ring shorter than its\nthermal wavelength, and one particle in one and three dimensions.\n\nThe golden runs of lattice_N16_M100 and free_N4_M16 are re-recorded: there other\nimages carry weight, so the fix changes the random draws. The other five chains\nare unchanged.\n\n* Test the default move sets on the torus against the exact free-boson values",
          "timestamp": "2026-12-02T16:25:29+01:00",
          "tree_id": "f05349745de5e8060bb17e6714cde5710eba0ba0",
          "url": "https://github.com/oameye/PIMC.jl/commit/b1b8c4023cbce225f19035071ad2e822d3aeca40"
        },
        "date": 1796225548985,
        "tool": "julia",
        "benches": [
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1160.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 289.1808118081181,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":271,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 65.46020408163265,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 18.9839518555667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 1.809,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.092,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 11.494494494494495,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 26.830150753768844,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 33.60926485397785,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 299.41634241245134,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":257,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 7006,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 46.424671385237616,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 3471.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 100.28525980911984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 676.2597402597403,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":154,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 20.448345035105316,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/defaults_N3_M12",
            "value": 17.00501002004008,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 19.65195586760281,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 31.473843058350102,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 16.557114228456914,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 17.085170340681362,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 20024,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/defaults_N3_M12",
            "value": 266.04716981132077,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":318,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 187.90853658536585,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":656,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4098.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 114.3525571273123,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":919,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 37.50403225806452,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 590.4581005586592,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":179,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/defaults_N3_M12",
            "value": 255.4732394366197,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":355,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 121.20930232558139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":903,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 35.28600201409869,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 84418,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 15957648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 470613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 274343,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 12870597,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 233747,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 153074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 730085,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 290399,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2468301,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 172998,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 609401,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 1955173,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 85862,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 5437854,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 459910,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 229881,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1250641,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 351813,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 152670,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 308596,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 620201,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 591.2067039106146,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":179,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 8189.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":3,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 2146.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 718828,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 3813891,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1363883,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 19251409,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 65154378,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2250693,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 6665015,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 3820886,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 10955497,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 785697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1566584,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1546512632,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 99959452,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 99729619,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 1306.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=9376\nallocs=79\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 1855.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 43288,
            "unit": "ns",
            "extra": "gctime=0\nmemory=76176\nallocs=94\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1188.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1210.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 1795.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/contact_N8_M20",
            "value": 10138129,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/defaults_N3_M12",
            "value": 508591,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/free_N4_M16",
            "value": 465793,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/lattice_N16_M100",
            "value": 7085847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/pair_N2_M10",
            "value": 369056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/trap_N1_M10",
            "value": 175858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/worm_N4_M16",
            "value": 382732,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "0ce89eda96175d78dadb953a250454a1c1f16531",
          "message": "Default move weights max(1, M/4) and a time-to-precision benchmark (#42)\n\n* Cost-balanced default move weights and a time-to-precision benchmark\n\ncanonical_moves and worm_moves give every window move M/4 attempts per\ndisplacement, which is where the measured variance of the energy per unit of CPU\ntime levels off (derivations §2). The Efficiency benchmarks time the default\nmove set bringing the energy to 1 %.\n\nThe golden run of the defaults workload is re-recorded: the new weights change\nthe order of random draws.\n\n* Benchmarks: three levels for the Sweeps and Efficiency groups\n\nEvery benchmark is category / scenario / parameter.\n\n* AGENTS.md: benchmarks have three levels\n\n* Default move weights: evidence from a scan over M, seed-averaged efficiency benchmark, decision record\n\nThe weight rule max(1, M/4) is unchanged. Its justification is rewritten from a scan over\nbead counts and seeds (benchmark/move_weights.jl): the gain has a plateau, not an optimum\nthat grows with M, and the rule is the largest tested form that loses in no system.\nThe Efficiency benchmark sums over three seeds, fails when a chain does not converge and\nleaves out worm workloads. Tests cover M not divisible by four, M = 3 and the worm set.",
          "timestamp": "2026-12-02T16:42:43+01:00",
          "tree_id": "6ef7ca3e440e7a85669d46a306ec532bbe361edf",
          "url": "https://github.com/oameye/PIMC.jl/commit/0ce89eda96175d78dadb953a250454a1c1f16531"
        },
        "date": 1796226446835,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 3564934369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 293509392,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 4850350564,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 8624287892,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 212327909,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 103794555,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1007.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 239.50611246943765,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":409,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 61.13021363173957,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":983,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 16.88877755511022,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 1.833,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.034,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 12.831831831831831,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 29.27035175879397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 28.877386934673368,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/free_N4_M16",
            "value": 224.0169133192389,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":473,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/lattice_N16_M100",
            "value": 5249.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/Density/trap_N1_M10",
            "value": 36.970766129032256,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/contact_N8_M20",
            "value": 2967.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/pair_N2_M10",
            "value": 105.88758029978587,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":934,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PairDistance/worm_N4_M16",
            "value": 614.3410404624277,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":173,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/contact_N8_M20",
            "value": 20.0802407221665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/defaults_N3_M12",
            "value": 14.359719438877756,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/free_N4_M16",
            "value": 17.370741482965933,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/lattice_N16_M100",
            "value": 31.617706237424546,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/pair_N2_M10",
            "value": 14.120240480961924,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/PermutationCycles/worm_N4_M16",
            "value": 16.889779559118235,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/contact_N8_M20",
            "value": 14372,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/defaults_N3_M12",
            "value": 221.14315352697096,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":482,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/free_N4_M16",
            "value": 144.37834549878346,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":822,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/lattice_N16_M100",
            "value": 3207.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/pair_N2_M10",
            "value": 94.04311251314405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":951,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/trap_N1_M10",
            "value": 30.93158953722334,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/ThermodynamicEnergy/worm_N4_M16",
            "value": 487.8666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":195,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/defaults_N3_M12",
            "value": 223.12896405919662,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":473,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/pair_N2_M10",
            "value": 106.13733905579399,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":932,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Measurements/VirialEnergy/trap_N1_M10",
            "value": 36.55991943605237,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 83336,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 8888419,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 404381,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 87001,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 26279478,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 197709,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 129877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 713538,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 270549,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2057338,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 125569,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 429028,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 1802113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 84368,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4266246,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 413845,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 192821,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1120323,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 315877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 136717,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 283168,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 608139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=16",
            "value": 485.319587628866,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":194,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=256",
            "value": 6840.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, Energy/M=64",
            "value": 1801.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 635421,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 3224712,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1135255,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 14692069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 49362166,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 1755793,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 4993135,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 3236721,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 9009393,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 685856,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1328979,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1350238716,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 87671499,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 87441599,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 1621.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=9376\nallocs=79\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2449.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 42324,
            "unit": "ns",
            "extra": "gctime=0\nmemory=76176\nallocs=94\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1618.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1700.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 2257.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 7770499,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 446484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 341116,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 6099094,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 330068,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 151980,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 333794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "374103d5fe55b025dd41540d28586ed34645b29e",
          "message": "Benchmarks: the Observables group and the scaling scenario carry the API names (#57)",
          "timestamp": "2026-12-02T16:51:46+01:00",
          "tree_id": "d2d146a374fcf500a6849169ad046989b0fd0205",
          "url": "https://github.com/oameye/PIMC.jl/commit/374103d5fe55b025dd41540d28586ed34645b29e"
        },
        "date": 1796227008286,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4520877074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 324991663,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6416050777,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 10814085125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 235951151,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 117811673,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1163,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 288.98175182481754,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":274,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 65.61632653061224,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 18.987963891675026,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.062,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.346,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 11.532532532532533,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 26.808040201005024,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 33.61329305135952,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 83509,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 15990853,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 373250,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 170088,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 13071503,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 235268,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 152202,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 827041,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 290472,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2353747,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 116359,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 610305,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2111699,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 86142,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 5433103,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 466551,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 231615,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1252323,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 354705,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 154299,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 306905,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 618683,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 267.315625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":320,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6512.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 46.179979777553086,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 3471.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 100.49628844114528,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 676.0584415584416,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":154,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 20.60280842527583,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 16.269539078156313,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 18.712136409227682,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 35.22255790533736,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 16.472945891783567,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 16.93386773547094,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 20000,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 267.6375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":320,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 207.8607142857143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":560,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4097.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 114.48748639825898,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":919,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 38.30241935483871,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 593.0279329608938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":179,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 255.1549295774648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":355,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 121.60686600221484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":903,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 35.29506545820745,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 593.3296089385475,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":179,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 8164.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":3,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2137.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 720250,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 3828869,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1338660,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 19053152,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 65015407,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2240056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 6665946,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 3853676,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 10845828,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 783987,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1553393,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1545350817,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 99688849,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 100152827,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1692624\nallocs=4341\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 1343.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=9376\nallocs=79\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 1857.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11304\nallocs=75\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 43077,
            "unit": "ns",
            "extra": "gctime=0\nmemory=76176\nallocs=94\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1193.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11168\nallocs=89\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1212.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14776\nallocs=70\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 1798.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11792\nallocs=84\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9874135,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 505140,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 468762,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 7010844,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 374159,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 177369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 376768,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "e2254c04e50f888637479aa794dda22e8564cc12",
          "message": "Cache the pair action of the current configuration (#43)\n\n* Cache the pair action of the current configuration\n\nMoves read the pair action of the links they replace from System.pairs and\nevaluate only the proposed links. The mutators in system.jl keep the cache\nexact: commits of accepted proposals, tail exchange, and a recomputation between\nparticles displaced together. check_invariants compares it bit for bit with the\nrecomputed values. ADR 0017 has the measurements.\n\nThe golden chains are unchanged.\n\n* Pair cache: validate commit labels, exact bridge ends, tests for stale reads and hard-core worms\n\ncommit_pairs! checks the exchanged labels it indexes with. propose_bridge! keeps\nboth fixed ends at their stored bits, since wrapping a coordinate on the edge of\nthe box need not be idempotent and the cache is compared bit for bit. A hard-core\nworm workload puts tail exchange and pruned pairs under the per-step invariant\ncheck, a corruption case tests the stale-pair error itself, and a worm against\ncanonical agreement test on three interacting bosons catches a read of an absent\nlink, which the invariants cannot see.",
          "timestamp": "2026-12-02T16:59:47+01:00",
          "tree_id": "171d0ebba71c4bb1f64fcbf67d5d067e7f19dff8",
          "url": "https://github.com/oameye/PIMC.jl/commit/e2254c04e50f888637479aa794dda22e8564cc12"
        },
        "date": 1796227549925,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4538653041,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 456610234,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8443343454,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14426859389,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 333958096,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 159281528,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1474.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 359.39130434782606,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":207,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 85.97401247401247,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":962,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 24.647590361445783,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.683,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.685,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 15.117234468937875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 34.671701913393754,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.04343434343434,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 114157,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 179027,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 16433821,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1255885,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 142397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 45637840,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 416131,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 203201,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1662274,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1857264,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 155631,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 415394,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2046279,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 162735,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 844967,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2811737,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 113467,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4240970,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 537980,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 364342,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1669356,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 430124,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 200470,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 359296,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1202108,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 755958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1166042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 337.75233644859816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":214,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 9000,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 58.15682281059063,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4397.285714285715,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 129.3097949886105,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":878,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 1362.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 635.3148148148148,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":162,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 27.923618090452262,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 20.519558676028083,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 23.93273092369478,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 45.644084934277046,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 20.527582748244733,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 21.205616850551657,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 23.320281124497992,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 26121,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 346.78801843317973,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":217,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 234.0074074074074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":405,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5338,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 147.16301703163018,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":822,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 49.41236068895643,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 719.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":125,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 2387.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 323.68859649122805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":228,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 153.29773869346732,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":796,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 46.045731707317074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":984,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 718.304,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":125,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 10348,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2626.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1087415,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 7582946,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2459015,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 18417279,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 56435876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2408371,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 6482743,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 5308443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 14681044,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1256519,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2491501,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2117832455,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 136980321,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 137303970,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713648\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3091.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11568\nallocs=89\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2973.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11736\nallocs=83\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 60576,
            "unit": "ns",
            "extra": "gctime=0\nmemory=77360\nallocs=102\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2430,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12288\nallocs=99\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1793.2222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15160\nallocs=78\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 5138.166666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=16400\nallocs=96\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 71519796,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1585664\nallocs=4293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 10607507,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 694189,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 611213,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 9718210,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 544805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 239229,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 548416,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 314070,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "74f565d80044575be4d7d6eb225eaf939c4887a1",
          "message": "Benchmarks: every Moves and Sweeps sample starts from the same state (#84)\n\nThe moves of a workload shared one system, so each benchmark started from the\nconfiguration the others left behind, in an order BenchmarkTools does not fix. Two runs of\nthe same code differed by up to 47 % (Moves / Displace / free_N4_M16) and Displace on the\nlattice read 14 ms or 25 ms. Every sample now runs on a copy of one thermalised\nconfiguration, with its moves, measurements and generator, so it follows the same\ntrajectory. Two runs of main now agree to 0.4 % in the median and 5.7 % at most.",
          "timestamp": "2026-12-03T08:12:21+01:00",
          "tree_id": "1021c3c08776cb6afb6bdbef4d89fa00ec237576",
          "url": "https://github.com/oameye/PIMC.jl/commit/74f565d80044575be4d7d6eb225eaf939c4887a1"
        },
        "date": 1796282230858,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 3611034112,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 385107244,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6223771320,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 11402295086,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 283758622,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 132548152,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1300,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 320.8193277310924,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":238,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 77.50567595459236,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":969,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 24.75602409638554,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 17.481963927855713,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 40.13118062563068,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 37.859879032258064,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 105199,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 209668,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 15381249,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1094893,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 121144,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 38185243,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 364484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 174706,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1935664,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1671872,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 119070,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 434910,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2584552,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 485314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 740772,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2455157,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 446085,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 3749310,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 486365,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 245411,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1470322,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 396031,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 163248,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 329639,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1075744,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 637316,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 950020,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 280.5993031358885,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":287,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6546,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 52.05679513184584,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4335.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 188.63691376701968,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":661,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 927.34375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":32,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 703.2464788732394,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":142,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 26.945728643216082,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.882765531062123,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 20.683049147442325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 48.40546006066734,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.772545090180362,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 18.65995975855131,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 19.929789368104313,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 18798,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 316.02966101694915,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":236,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 181.71014492753622,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":690,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4104.857142857143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 135.37816091954022,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":870,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 41.10191725529768,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 692.6802721088435,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":147,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1888.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 319.49785407725324,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":233,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 156.3625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":800,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 50.278622087132725,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 690.0402684563759,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":149,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 9814,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2512.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 919530,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 6550931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2168177,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 14981047,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 45966672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 1985278,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 5335123,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4722648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 13501849,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1076908,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2230752,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1692407058,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 109469021,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 109767303,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713648\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2964.4444444444443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11568\nallocs=89\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2874.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11736\nallocs=83\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 61162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=77360\nallocs=102\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2322.4444444444443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12288\nallocs=99\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2156.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15160\nallocs=78\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 4844,
            "unit": "ns",
            "extra": "gctime=0\nmemory=16400\nallocs=96\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 58247548,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1585664\nallocs=4293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9570484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 611659,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 479771,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 10659910,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 470847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 182805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 339039,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 678650,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "52a7711d09502f0c8e0f6105bbaa90dfbcf00f11",
          "message": "Fix: wrap stays in the box [-L/2, L/2) and leaves a coordinate of the box as it is (#66)\n\n* Fix: wrap stays in the box [-L/2, L/2) and leaves a coordinate of the box as it is\n\nwrap(x, L) = x - L floor((x + L/2)/L) could round one unit in the last place below -L/2,\nand moved a coordinate on the edge of the box: wrap(prevfloat(1.5), 3.0) gave\n-1.5000000000000002. It now subtracts the nearest period, which is zero and exact for every\ncoordinate of the box, and brings the rounding excess at the edges back into the interval.\n\ncheck_invariants requires the half-open box, and propose_bridge! no longer restores the\nfirst column of a bridge, which wrapping leaves untouched.\n\nThe golden chains are unchanged: the two forms differ only for a coordinate within a few\nunits in the last place of an edge.\n\n* wrap: both edge tests read the nearest-period remainder, shortening the dependency chain\n\nThe same function as before for every finite input (bitwise on 3e7 inputs over\ntwelve box lengths, and by case analysis), so the golden chains are unchanged.\nThe box test now also wraps finite floats of every magnitude.\n\nBenchmark: Moves / Displace / free_N4_M16.",
          "timestamp": "2026-12-03T08:14:21+01:00",
          "tree_id": "64dd950510bb4be8572d5771b9b783f49de8f656",
          "url": "https://github.com/oameye/PIMC.jl/commit/52a7711d09502f0c8e0f6105bbaa90dfbcf00f11"
        },
        "date": 1796282550382,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4628766195,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 497217755,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8142403627,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14765723379,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 364401824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 176738880,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1728.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 420.13065326633165,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 104.20338983050847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":944,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 31.56639839034205,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 3.475,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 5.227,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 22.6144578313253,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 51.893509127789045,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 48.473684210526315,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 133481,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 264868,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 20041655,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1491491,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 182835,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 50667832,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 507663,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 234292,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2647728,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 2196951,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 150286,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 554443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3282501,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 586491,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 956307,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 3115932,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 544558,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4784839,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 619962,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 317697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1911652,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 502185,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 208543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 417537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1374245,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 808405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1208746,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 359.91866028708137,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":209,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 8589.333333333334,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":3,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 66.517911975435,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":977,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 5995,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 245.8718592964824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":398,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 1288.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 979.2857142857143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":14,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 27.609045226130654,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.75250501002004,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 22.313253012048193,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 58.32586558044807,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.440881763527056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 22.019057171514543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 20.94383149448345,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 24257,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 410.115,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":200,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 234.00456621004565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":438,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5289.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 174.0260989010989,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":728,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 52.97360406091371,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 894,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":45,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 2424.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 411.515,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":200,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 200.6873949579832,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":595,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 64.75485188968335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":979,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 895.3333333333334,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":45,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 12749,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3257.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1191340,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 7913150,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2794408,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 19658686,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 60350246,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2579726,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 6928250,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 6175208,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 17318480,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1407064,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2774070,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2187923164,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 140565961,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 140579567,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713648\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3474,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11568\nallocs=89\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3395.125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11736\nallocs=83\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 78497,
            "unit": "ns",
            "extra": "gctime=0\nmemory=77360\nallocs=102\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2582.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12288\nallocs=99\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2498.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15160\nallocs=78\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 5919,
            "unit": "ns",
            "extra": "gctime=0\nmemory=16400\nallocs=96\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 74375445,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1585664\nallocs=4293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 12351985,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 785520,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 635374,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14058559,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 611018,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 240010,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 432069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 880272,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "10fd7264d13291e0cd6400a6f5b950c92682f6e7",
          "message": "The periodic box must fit the periods of the potential (#60)\n\n* Derivations: the thesis ring lattice is outside the regime of the image sum\n\n* Derivations: thesis boxes, tuned windows and the measured image weight\n\n* System rejects a box that does not fit the period of the potential (#69)\n\nThe potential interface declares its periods along the box axes with\nPIMC.periods(V), empty by default. OpticalLattice computes them from the\nwave-vector differences (sqrt(n) for integer_lattice(n)), and reports Inf\nalong an axis without a period. System throws an ArgumentError when L is not\na whole multiple of every period, to a relative 1e-8, since otherwise the\nperiodic boundary cuts the potential with a seam. ADR 0023 records the\ndecision and the rescaling alternative that was not adopted.\n\nNo workload, test or benchmark used an incommensurate box, so the recorded\nruns are bit-identical.\n\n* Ring-lattice example in a box that fits the lattice (#69)\n\nL = 10 holds four unit cells of the n = 25 lattice (period 5); the old box\nL = 16 cut it with a seam and is now rejected. The header cites Ch. 5 of the\nthesis with its parameters (N = 20, M = 200, beta = 5) and says why the thesis\nbox L = 8 is not used. The moves are the default canonical set.\n\n* CI runs the example scripts with 1 % of their steps\n\nThe examples read PIMC_EXAMPLE_FRACTION, the share of their step counts to\nrun. make examples runs every script in examples/ with 0.01 in build/examples,\nwhich receives the plots, and the Examples workflow runs it when the package,\nthe examples, the Makefile or the workflow changes.\n\nCloses #59\n\n* Derivations: the thesis ring-lattice paragraph in its final, short form\n\nThe image weight and the before/after comparison are in #54; the paragraph\nkeeps the result and points to ADR 0023 for the boxes.\n\n* Examples are not run in CI\n\nThe Examples workflow, the make target and the step-fraction switch in the example\nscripts are removed. Running the examples belongs to the documentation build.",
          "timestamp": "2026-12-03T08:45:44+01:00",
          "tree_id": "d0624dfdd9f8b635f951101ed30044b41012a2ce",
          "url": "https://github.com/oameye/PIMC.jl/commit/10fd7264d13291e0cd6400a6f5b950c92682f6e7"
        },
        "date": 1796284233523,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 3628670458,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 394124665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6324028016,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 11514305858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 287364063,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 135187164,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1358,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 331.24888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":225,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 81.88946280991736,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 26.35075376884422,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.433,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 17.490981963927855,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 40.04036326942482,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 37.65725806451613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 105488,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 210095,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 15742030,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1175570,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 145578,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 39578014,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 398166,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 185708,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2084019,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1720836,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 119529,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 433849,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2585619,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 482532,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 742481,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2446502,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 444886,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 3750424,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 487109,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 249073,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1487916,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 397034,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 162833,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 329223,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1077112,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 639147,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 955300,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 278.79655172413794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":290,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6573.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 51.60953346855984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4737.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 229.26792452830188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":530,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 926.8709677419355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":31,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 702.8671328671329,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":143,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 26.472361809045225,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.89178356713427,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 20.552657973921765,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 45.416582406471186,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.741482965931862,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 19.246740220661987,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 20.09027081243731,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 18778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 325.91101694915255,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":236,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 181.5768115942029,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":690,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4109,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 147.4390804597701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":870,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 41.19172552976791,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 693.5510204081633,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":147,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1888.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 328.7393162393162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":234,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 165.87375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":800,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 50.3080040526849,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 690.2837837837837,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":148,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 9794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2511.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 942600,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 6945193,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2236697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 14974116,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 46082224,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2010439,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 5460672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4794215,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 13520405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1096170,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2204049,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1680179403,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 109346768,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 109866174,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713648\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2970.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11568\nallocs=89\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2857.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11736\nallocs=83\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 59359,
            "unit": "ns",
            "extra": "gctime=0\nmemory=77888\nallocs=114\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2255.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12288\nallocs=99\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1978,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15160\nallocs=78\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 4697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=16400\nallocs=96\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 58240089,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1585664\nallocs=4293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9662029,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 621410,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 499277,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 10963593,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 482702,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 187010,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 346398,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 685426,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "b590ca71e18db75eff557536f07f09f85f615cc1",
          "message": "Superfluid fraction: the winding estimator for periodic boxes and the area estimator for traps (#63)\n\n* Superfluid fraction from the winding-number estimator\n\nSuperfluidFraction(s) accumulates L²E[W²|X]/(2dλβN) for a system in a periodic\nbox, with the images of every link summed over, and rejects a confining\npotential. Tested against the exact fraction of ideal bosons on the torus,\nincluding links that carry image weight. No recorded chain changes.\n\n* SuperfluidFraction: the systems it applies to, and what it measures in a lattice\n\nThe docstring and derivations §14 state that the winding estimator applies to systems\nuniform or periodic in the box, and that in an optical lattice it is the superfluid\nstiffness in units of the free mass (m/m* for ideal bosons at zero temperature), averaged\nover the box axes, for a lattice that fits the box a whole number of times.\nimages_N3_M4 carries the estimator, so its image branch runs under the workload checks.\n\n* Rotational superfluid fraction: the area estimator, exact at finite M\n\nRotationalSuperfluidFraction(s; nbins, rmax) gives ρ_s/ρ = 1 - I/I_cl for a confined\nsystem, the non-classical rotational inertia about the axis normal to the plane of the\nfirst two coordinates:\nρ_s/ρ = ⟨Σ|Δr⊥|²/(4λM) + A²/(λ²β)⟩ / ⟨Σ r⊥²/(2λM)⟩. The link term makes it the\ncurvature of ln Z_M(ω) at the bead count of the run; without it the area formula reads\n0.106 for one trapped particle at β = 1, M = 10, where the exact value is 0.148.\ndistribution gives the local fraction from the same pieces binned by r⊥.\n\nThe ratio of the two averages is accumulated by RatioAccumulator, whose error is the\ndelta-method error of the linearised series under the blocking of BinningAccumulator.\nThe exact reference for ideal bosons in the rotating trap is the closed-form cycle\nrecursion of Z_M(ω) (derivations §15), checked against a finite difference over the\ntwisted modes and the continuum limit. pair_N2_M10 carries the estimator. Observables draw\nno random numbers, so the recorded chains are unchanged.\n\n* Docs: the complex coordinate written so the spell check reads it\n\n* ADR 0025: the rotational fraction; the ratio error through block_variance\n\nThe decision record states the link term that makes the area estimator the exact\ncurvature of ln Z_M at finite M, the separate type, the ratio accumulator, the local\nfraction as its distribution, and what was not adopted. RatioAccumulator now reads its\nmeans through estimate and its variances through block_variance alone, so that a change of\nthe fields of BinningAccumulator leaves it untouched.\n\n* Rotational fraction: exact only in a box far larger than the cloud\n\nDerivations §15 and the docstring state the condition: no bead near the box edge and no\nlink with image weight, under which the torus samples the trap in free space and the image\nmoments of the energies equal the minimum-image values. The rotation is not a symmetry of\nthe torus, so an image average would not repair the estimator where it fails. A test\nchecks that boxes of L = 12 and 400 give the same estimate, the exact one, and that L = 6\nreads a fraction far above it.\n\n* RotationalSuperfluidFraction refuses a box below six cloud sizes, through check_cloud_in_box",
          "timestamp": "2026-12-03T08:50:19+01:00",
          "tree_id": "7e4b008053929081427daf18db8458f16be17750",
          "url": "https://github.com/oameye/PIMC.jl/commit/b590ca71e18db75eff557536f07f09f85f615cc1"
        },
        "date": 1796284637942,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4803267939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 535781900,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8314841876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 6390260130,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14477836840,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 396199586,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 179037437,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 519431962,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1988207192,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1794.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 444.3686868686869,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":198,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 104.89607635206787,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 30.308853118712275,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 3.085,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 24.412650602409638,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 53.195939086294416,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.888888888888886,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 143429,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 189496,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 21564696,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1577797,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 195969,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 110958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 53024955,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 518765,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 222347,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2354145,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 2889953,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 410552,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 468631,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3453262,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 662786,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 1001523,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 1250932,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 3056577,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 585090,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4937894,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 721696,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 358133,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 227979,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1925951,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 576413,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 237036,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 785116,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1652206,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 1006693,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1399822,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 395.6180904522613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 9618,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 71.00616649537513,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":973,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 10469,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 331.7857142857143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":224,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 1955.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 1721.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 31.46780684104628,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 18.54062186559679,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 23.64859437751004,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 19.173520561685056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 53.24771573604061,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.836509528585758,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 20.569709127382147,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 20.208625877632898,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 345.8807339449541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":218,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/SuperfluidFraction/free_N4_M16",
            "value": 311.0836820083682,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":239,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/SuperfluidFraction/images_N3_M4",
            "value": 927.6875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":32,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/SuperfluidFraction/lattice_N16_M100",
            "value": 6552.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 24866,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 470.5255102040816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 278.4551724137931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":290,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 1053.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5864.333333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 207.56036036036036,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":555,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 63.220408163265304,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 992.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 2073.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 590.4972067039106,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":179,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 292.5827067669173,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":266,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 106.32972972972973,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":925,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 322.9342105263158,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":228,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 3448.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 992.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 13466,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3572.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1305245,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 8359346,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 3071187,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 21200470,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 66872699,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2714304,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 7379903,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 6614356,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 18980728,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1497966,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 3009525,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 105648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 5166897,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 766110,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2292093042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 147383587,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 149623068,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713664\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3700.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11584\nallocs=89\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 4040.125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17544\nallocs=109\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2459.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10976\nallocs=105\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 81042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=79584\nallocs=124\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3203.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18064\nallocs=127\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2404.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15176\nallocs=78\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 7464,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33096\nallocs=99\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 78426410,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602360\nallocs=4296\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 13339256,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 909060,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 766621,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 1088606,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14877922,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 722037,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 273655,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 1035266,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1195980,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "71cd70d29ad70157e0d13e7b7d340a256d32dc7c",
          "message": "WindingSuperfluidFraction: the winding estimator is named for its response (#87)\n\n* AGENTS.md: breaking changes to the public API are free while the package has no release\n\n* SuperfluidFraction becomes WindingSuperfluidFraction\n\nThe winding and the rotational estimator measure different responses and are\ndifferent numbers where both are defined, so each is named for its response and\nneither holds the plain name. ADR 0025 records the naming.",
          "timestamp": "2026-12-03T09:26:53+01:00",
          "tree_id": "58a30aa0e28fcbabe815f751946905579df97f1d",
          "url": "https://github.com/oameye/PIMC.jl/commit/71cd70d29ad70157e0d13e7b7d340a256d32dc7c"
        },
        "date": 1796286767680,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 3642923700,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 388154460,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6339271399,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 5058197290,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 11735396451,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 286581669,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 135812314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 383112358,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1565697104,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1361.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 333.3066666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":225,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 82.49070247933884,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 24.796184738955823,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.433,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.596,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 17.480961923847694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 40.11099899091826,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 37.80846774193548,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 100772,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 138028,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 15813644,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1175515,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 144408,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 79891,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 41374698,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 398183,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 188295,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1735930,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 2169045,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 282367,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 334535,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2590277,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 458562,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 736982,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 948952,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2430887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 426203,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 3754864,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 488788,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 249948,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 161734,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1487508,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 398071,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 164468,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 539976,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1235837,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 726006,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1066761,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 279.63698630136986,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":292,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6682,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 51.91379310344828,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4330.857142857143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 188.47194244604316,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":695,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 929.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":30,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 703.020979020979,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":143,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 25.05722891566265,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.892785571142284,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 21.075225677031092,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 18.463390170511534,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 47.8685540950455,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.772545090180362,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 19.236710130391174,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 19.256770310932797,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 235.9619952494062,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":421,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 18678,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 320.3965517241379,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":232,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 200.65546218487395,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":595,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 809.3793103448276,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":87,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4378.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 139.10256410256412,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":858,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 45.45803842264914,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 690.9121621621622,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":148,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1559.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 419.22613065326635,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 216.50968992248062,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":516,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 83.28941908713693,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":964,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 238.8595641646489,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":413,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 2696.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 239.99511002444987,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":409,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 740.0873015873016,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":126,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 5236.166666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 694.3355704697987,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":149,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 9755,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2496,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 938938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 6896469,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2297281,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 15302820,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 47037022,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2005710,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 5452848,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4822035,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 13581891,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1092972,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2219422,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 95765,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 4923593,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 717483,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1692693980,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 109608097,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 109576178,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713664\nallocs=4353\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3074.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11584\nallocs=89\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3679.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17544\nallocs=109\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2128.777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10976\nallocs=105\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 62735,
            "unit": "ns",
            "extra": "gctime=0\nmemory=79584\nallocs=124\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2998.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18064\nallocs=127\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2246.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15176\nallocs=78\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 5516.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33096\nallocs=99\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 58121090,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602360\nallocs=4296\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9712859,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 630101,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 550471,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 809371,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 11861598,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 515098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 193382,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 705634,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 824714,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "e39f279e75fcb1c49565ec41ba75e09df6dadd3e",
          "message": "estimate reports the effective sample size; calibration tests of the error bars (#74)\n\n* Worm: a largest gap, moves at both ends, Reshape in G, a median sector weight\n\nThe G sector now ends at the largest gap of OpenClose, which the open worm\nrecords; AdvanceRecede acts at the head and at the tail and does not recede\nbeyond that gap; Reshape acts in both sectors on windows away from the gap;\nthermalise! leaves the median of the sector weights it went through, with a\ntarget of half of the OpenClose attempts in G. worm_moves takes a largest\ngap of M/2.\n\nMeasured causes of the long stays in G and of the collapsed sector weights\nare in docs/derivations.md §12.4, the decision and the alternatives in\nADR 0021.\n\nGolden files: the two worm workloads are re-recorded. This is intended: the\nG sector is a different extended ensemble (gap limit), AdvanceRecede draws\nan end before the direction, and Reshape draws in G. The six chains without\nworm moves are bit-identical.\n\nThe Efficiency benchmark runs the worm workloads under the scenario\n\"Energy to 1 %, worm moves\".\n\n* Derivations and ADR 0021: stays in G and the spread of the tuned weight at the defaults\n\n* thermalise! refuses a sector weight that did not settle; tests for #70\n\nWhen the middle half of the tuning windows of OpenClose spans more than a\nfactor of about 100, their median is not a tuned weight: thermalise! throws\nafter its steps and leaves the level for a further call, so a measurement\ncannot start from a weight that was only passing through.\n\nThe reproduction of #70 (two bosons with a harmonic pair interaction, seeds\n1001 to 1400, 20,000 thermalisation steps) is a test: every seed leaves a\nweight within a factor of three of the others, and seed 1198, which measured\nan exchange fraction of zero, agrees with the exact value.\n\n* Derivations: the worm weight scan after the change, and the settle check\n\n* ADR for the worm G sector takes number 0020\n\n* thermalise!: the unsettled sector weight error says what to do, and a test that following it works\n\n* worm_moves: the largest gap is M/2 in a confining potential and M - 1 otherwise\n\n* Displace acts in the G sector, over the present beads and links\n\nThe open worldline moves with its cycle; the potential of the absent beads and the pair\naction of absent links carry no weight. Stationarity with Displace dominating beside the\nworm moves against the exact P(G), energy and pair distance (docs/derivations.md §4).\n\n* Golden: re-record the two worm workloads\n\nIntended change of the random-draw order: Displace now draws in the G sector. The six\nchains without worm moves are bit-identical.\n\n* Derivations and ADR 0020: the gap and target scans at the final state, Displace in G, the tail Swap not adopted\n\n* OpenClose: thermalise! resumes the tuning where it stopped, measure! refuses an unsettled sector weight\n\nEach thermalise! call used to reset the tuning walk to the median of all\nwindows, which anchored the weight at its first value when the calls were\nshort: 200 calls of 1000 steps from a weight of 1e4 left 2.1e3, reported as\nsettled. The median is now only the weight left for the measurement, the\nnext call resumes from the tuning level, and pieces equal one call bit for\nbit. thermalise! no longer throws; measure! throws an ArgumentError when the\nweight has not settled.\n\nThe seed bounds in test/moves/worm.jl compare every weight with the median\nover seeds instead of the extremes, and the exchange check runs on the seed\nfarthest from the median.\n\n* OpenClose: closing takes the largest gap from the open worm\n\nThe worm records its limit when it opens; close now reads it for C and no\nlonger compares the gap with the closing move's own limit, so the limit has\none owner while a worm is open.\n\n* Stationarity: AdvanceRecede on a shifted trap, where its acceptances fall below one at both ends\n\nIn the unshifted trap no recede is refused, so the bead ranges charged at\neither end went untested. Two cases on a user potential V = k x^2/2 - c\nagainst the exact P(G), which gains the factor exp(tau c (1-g)).\n\n* Derivations and ADR 0020: tuning resumes across calls, measure! checks the weight, close reads the worm's limit, the shifted-trap tests\n\n* Tests: calibration of the error bars over independent seeds\n\nThe pulls (estimate - exact)/error of many independent runs must have zero mean\nand unit variance. The blocking accumulator is tested on AR(1) series with a\nknown variance of the mean, and the energy and exchange-fraction observables on\nfour systems with exact finite-M references, 120 seeds each, with the canonical\nand the worm moves.\n\nRuns too short for their autocorrelation time report too small an error; two\nsuch cases are recorded as broken (issue 71).\n\n* Tests: 100 seeds per system keep the calibration file under a minute on CI\n\n* estimate reports the effective sample size\n\nestimate returns (; mean, error, effective_samples), with n_eff = σ²/error²\nthe number of independent samples the error stands for. The docstring\nstates the measured regimes: unreliable below about 40, calibrated above\nabout 200. A series without fluctuations reports error 0 and n_eff = 0:\nthe accumulator sums deviations from the first sample, so its variances\nare exactly zero instead of a rounding remainder. Means are unchanged bit\nfor bit; the golden files stay as recorded.\n\nThe Efficiency benchmark stops a chain only at 200 effective samples.\nDecision in ADR 0024, derivation in docs/derivations.md §13.\n\nCloses #71\n\n* Tests: calibration tests the effective sample size, runs faster, and adds canonical moves on the torus\n\nThe short AR(1) run and the rarely proposed Permute are no longer broken\ncases: they assert that every such run reports fewer effective samples\nthan a calibrated error needs, and AR(1) runs sorted by their effective\nsample size are calibrated above 200 and far too wide below 40. Every\nphysical chain must report more than 64.\n\nMeasured steps are set per system for a few hundred effective samples\n(12,000 to 48,000), thermalisation 2,000 canonical and 5,000 worm, and the\nAR(1) cases drop the duplicated long series. Under coverage the file takes\n25 s locally against 46 s before. Seeds per system stay at 100.\n\n* Tests: calibration of two worm bosons with a harmonic pair, and one thermalisation for all\n\nThe system of issue 70 joins the calibration cases now that its sector\nweight settles: two bosons with HarmonicPair(2.0) under worm_moves, energy\nand exchange fraction, 100 seeds including 1198 and 1331, whose weight once\ncollapsed. Under the tuner that settles the weight, 2,000 thermalisation\nsteps suffice for every worm case: over 13,700 chains with 1,000 to 5,000\nsteps none threw and none reported fewer than 64 effective samples, so the\nper-case thermalisation is gone. A thermalisation that throws fails the test.\n\n* AGENTS.md: breaking changes to the public API are free while the package has no release\n\n* SuperfluidFraction becomes WindingSuperfluidFraction\n\nThe winding and the rotational estimator measure different responses and are\ndifferent numbers where both are defined, so each is named for its response and\nneither holds the plain name. ADR 0025 records the naming.",
          "timestamp": "2026-12-03T09:30:34+01:00",
          "tree_id": "a6b814994536d2954752215fd727d556510ddc9b",
          "url": "https://github.com/oameye/PIMC.jl/commit/e39f279e75fcb1c49565ec41ba75e09df6dadd3e"
        },
        "date": 1796287037852,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 2685244348,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 292297043,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 4613315893,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 3719327406,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 8647743018,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 212661235,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 100995452,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 309991518,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1232432537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1058.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 247.77918781725887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":394,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 60.955193482688394,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 16.276553106212425,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 1.852,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 2.894,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 12.18018018018018,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 27.87035175879397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 27.749748743718595,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 75362,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 104215,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 11567388,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 882541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 99197,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 54391,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 28477125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 279565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 141430,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1256976,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1598454,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 200607,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 238605,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 1886571,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 351532,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 537749,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 718637,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 1759182,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 321698,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 2648973,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 362828,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 198274,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 135681,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1056839,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 295128,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 132076,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 401527,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 857523,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 612380,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 791365,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 214.89142857142858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":525,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 4908.714285714285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 36.11189516129032,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 2981.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 100.75397667020148,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 566.7297297297297,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":185,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 429.03015075376885,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 19.30591775325978,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 14.590180360721442,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 16.06613226452906,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 14.67134268537074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 31.072434607645874,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 14.490981963927856,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 15.814629258517034,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 15.855711422845692,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 183.5412087912088,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":728,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 13630,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 223.24663677130044,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":446,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 158.84407216494844,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":776,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 526.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":190,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 3713,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 96.08350951374207,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":946,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 31.827967806841045,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 504.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":195,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1164.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 284.4744525547445,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":274,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 140.2902097902098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":858,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 53.728658536585364,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":984,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 195.44237288135594,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":590,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 1906.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 195.2108626198083,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":626,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 509.3489583333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":192,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 4293.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 485.6461538461538,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":195,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 6874.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 1841.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 722293,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5110890,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1596361,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 10696195,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 34009979,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 1467530,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 3781626,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 3582701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 9434341,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 809292,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1677020,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 63364,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 3188015,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 472471,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1281128824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 82197381,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 82187116,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713856\nallocs=4356\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11776\nallocs=92\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2968.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17800\nallocs=113\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 1625.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11232\nallocs=109\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 38767,
            "unit": "ns",
            "extra": "gctime=0\nmemory=79776\nallocs=127\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1996.3333333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18512\nallocs=134\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1557.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15304\nallocs=80\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 3744,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33288\nallocs=102\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 43510137,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602552\nallocs=4299\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 6931760,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 484490,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 418682,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 603716,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 8427581,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 394155,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 149853,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 532729,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 611467,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "c766cc22b714efef72862ebdd0b4c3c3390fb57f",
          "message": "Tests: exact G-sector fractions on a torus and the thesis worm benchmark (#81)\n\n- Worm: a largest gap, moves at both ends, Reshape in G, a median sector weight\n- Derivations and ADR 0021: stays in G and the spread of the tuned weight at the defaults\n- thermalise! refuses a sector weight that did not settle; tests for #70\n- Derivations: the worm weight scan after the change, and the settle check\n- ADR for the worm G sector takes number 0020\n- thermalise!: the unsettled sector weight error says what to do, and a test that following it works\n- worm_moves: the largest gap is M/2 in a confining potential and M - 1 otherwise\n- Displace acts in the G sector, over the present beads and links\n- Golden: re-record the two worm workloads\n- Derivations and ADR 0020: the gap and target scans at the final state, Displace in G, the tail Swap not adopted\n- OpenClose: thermalise! resumes the tuning where it stopped, measure! refuses an unsettled sector weight\n- OpenClose: closing takes the largest gap from the open worm\n- Stationarity: AdvanceRecede on a shifted trap, where its acceptances fall below one at both ends\n- Derivations and ADR 0020: tuning resumes across calls, measure! checks the weight, close reads the worm's limit, the shifted-trap tests\n- Tests: calibration of the error bars over independent seeds\n- Tests: 100 seeds per system keep the calibration file under a minute on CI\n- estimate reports the effective sample size\n- Tests: calibration tests the effective sample size, runs faster, and adds canonical moves on the torus\n- Tests: calibration of two worm bosons with a harmonic pair, and one thermalisation for all\n- Tests: exact G-sector fractions on a torus and the thesis worm benchmark\n- Tests: the G fraction only where Close is bounded, with the worm's gap limit\n- worm_head, worm_tail and worm_gap: public reads of the open worldline\n- Tests and derivations: the exact head-to-tail distribution of the worm\n- ADR 0027: the open worldline is read through worm_head, worm_tail and worm_gap\n- Stationarity: the shifted-trap AdvanceRecede cases on a ring, where Close is bounded\n- AGENTS.md: breaking changes to the public API are free while the package has no release\n- SuperfluidFraction becomes WindingSuperfluidFraction",
          "timestamp": "2026-12-03T09:17:01Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/c766cc22b714efef72862ebdd0b4c3c3390fb57f"
        },
        "date": 1796289847044,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4848725210,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 530853794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8401770140,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 6396548365,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14467304122,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 385583631,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 179722878,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 517259199,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1997055085,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1788.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 441.6868686868687,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":198,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 105.74148936170212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":940,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 30.277665995975855,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 3.095,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 5.249,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 24.694779116465863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 55.02741116751269,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.88787878787879,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 141336,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 191430,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 21635721,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1577131,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 195828,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 111039,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 51689192,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 517792,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 222066,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2358048,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 2893813,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 405672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 459984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3437234,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 656914,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 997212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 1248263,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 3055346,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 575801,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4953450,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 702929,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 359866,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 228388,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1882700,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 565360,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 240661,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 769094,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1658103,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 1012200,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1404937,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 390.48258706467664,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":201,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 9277,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 72.05544147843942,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":974,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 8826.333333333334,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":3,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 335.7873303167421,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":221,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 2098.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 1448.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 30.267605633802816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 19.03309929789368,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 22.552208835341364,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 18.95285857572718,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 51.63045685279188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 18.058174523570713,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 20.429287863590773,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 20.590772316950854,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 345.06912442396316,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":217,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 25137,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 467.76020408163265,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 278.19520547945206,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":292,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 1043.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5889.333333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 207.85688073394496,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":545,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 63.046938775510206,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 993.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 2088.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 588.4333333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":180,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 291.3524904214559,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":261,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 106.41621621621621,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":925,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 319.48497854077254,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":233,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 3438.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 311.0833333333333,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":240,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 916.6944444444445,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":36,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 6568.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 992.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 13385,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3520.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1297663,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 8424490,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 3100939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 21209803,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 67793162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2718262,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 7405858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 6623291,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 19281090,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1523377,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 3029351,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 105959,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 5168430,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 766097,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2295446895,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 147738537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 147966806,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713856\nallocs=4356\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3674.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11776\nallocs=92\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3834.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17800\nallocs=113\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2434.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11232\nallocs=109\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 77465,
            "unit": "ns",
            "extra": "gctime=0\nmemory=79776\nallocs=127\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 2988.125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18512\nallocs=134\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2194.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15304\nallocs=80\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 6622.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33288\nallocs=102\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 77888528,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602552\nallocs=4299\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 13368994,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 899993,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 766753,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 1083432,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14673314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 735296,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 270209,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 1036303,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1192378,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "c2bc8da3a6cce884375f23a4f97a478cdf1a4989",
          "message": "Tests: invariants that need no exact solution (#78)\n\n- Tests: invariants that need no exact solution\n- Tests: many short replicas and a family threshold for the invariants\n- permutation(s): a read-only view of the permutation; the slice test sees the closing link\n- Tests: slice translation in shorter chains\n- System docstring: the metastable state of a whole-box start, as measured\n- System docstring: the chain at L = 32 left the metastable state during its run\n- permutation docstring: in the G sector only the head's closing link can be absent\n- Tests: worm chains from the default start, now that the worm returns to Z",
          "timestamp": "2026-12-03T09:17:01Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/c2bc8da3a6cce884375f23a4f97a478cdf1a4989"
        },
        "date": 1796290150378,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 2724371976,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 294223237,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 4716029446,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 3822837358,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 8639424677,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 218052032,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 101429918,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 305665700,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1235503346,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1056.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 259.70773638968484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":349,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 63.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 17.079158316633265,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 1.872,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.054,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 12.971971971971971,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 29.66331658291457,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 28.947738693467336,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 77477,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 107183,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 12166824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 889822,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 102075,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 57487,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 29877470,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 293406,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 143458,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1327197,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1686913,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 210550,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 248137,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 1911283,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 355900,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 561151,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 747264,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 1832420,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 320497,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 2764639,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 369931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 195016,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 131800,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1101242,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 289931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 131680,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 407129,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 890543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 561673,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 821058,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 222.96761904761905,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":525,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 5159.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 37.900201612903224,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 2997.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 102.171974522293,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":942,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 587.5027322404371,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":183,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 444.34170854271355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 19.939819458375126,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 14.250501002004007,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 16.84869739478958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 15.173346693386774,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 32.25251509054326,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 15.07314629258517,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 15.935871743486974,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 15.81563126252505,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 165.63695937090432,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":763,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 14272,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 235.76456876456876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":429,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 165.2425032594524,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":767,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 556.187165775401,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":187,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 3774.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 101.10816542948038,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 33.64551863041289,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":993,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 511.03076923076924,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":195,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1162.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 292.0458015267176,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":262,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 144.81796690307328,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":846,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 56.640243902439025,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":984,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 210.42,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":600,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 1965,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 205.6386554621849,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":595,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 538.3947368421053,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":190,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 4531.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 514.3523316062176,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":193,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 7486.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 1965.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 739899,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5201203,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1684257,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 11516459,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 36140220,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 1563589,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 3978405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 3723929,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 9930582,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 842206,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 1727276,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 67231,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 3343496,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 496861,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 1334616012,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 86225714,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 86300694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1713856\nallocs=4356\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2509.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11776\nallocs=92\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2634,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17800\nallocs=113\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 1602.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11232\nallocs=109\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 40491,
            "unit": "ns",
            "extra": "gctime=0\nmemory=79776\nallocs=127\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1942.888888888889,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18512\nallocs=134\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1498.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15304\nallocs=80\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 3923,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33288\nallocs=102\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 45136738,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602552\nallocs=4299\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 7106248,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 503434,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 422722,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 630473,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 8720296,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 403767,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 158993,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 523120,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 611355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "c04c781d02a39f3eb9aa7608d06de7e793d1ae64",
          "message": "Takahashi-Imada action as a type parameter of System (#75)\n\n- The link weight is the torus propagator: energy from the image-averaged link length\n- Energy: look for link images once per configuration\n- Docs: the image average of the energy names its test\n- Estimators: the longest link with ifelse in place of max\n- ADR 0022: the nearest-image energy of the short ring is 0.07842\n- VirialEnergy: subtract the image excess of the links; exact tests with coarse links\n- Guards for the image sums and for the virial estimator\n- Tests: the trapped coarse-link scenario at a coarser step\n- Derivations: fourth-order action, comparison of Takahashi-Imada and Chin\n- Derivations: every estimator under the Takahashi-Imada action, checked exactly\n- Takahashi-Imada action as a type parameter of System\n- Tests: the grid trace without LinearAlgebra; ADR renumbered to 0021\n- Workloads: the Takahashi-Imada lattice measures what the primitive lattice does; ADR 0021 states the measured cost\n- One pass for the potential and its gradient; VirialEnergy under Takahashi-Imada\n- Tests: Takahashi-Imada in the lattice against a transfer matrix, virial and density exactly\n- Takahashi-Imada with a contact pair propagator is fourth order for two particles\n- Derivations and ADR 0021: one-pass evaluation, the virial estimator, the lattice and the contact pair\n- Takahashi-Imada with image-summed links: exact test, derivations; helper renamed\n- Tests: Takahashi-Imada virial scenarios in boxes of six cloud sizes\n- TakahashiImada: derivatives and pair propagator declared by traits, checked at construction\n- Tests: the Takahashi-Imada coarse-link ring at beta = 16\n- Golden: the Takahashi-Imada worm workload re-recorded on the current worm moves",
          "timestamp": "2026-12-03T09:17:02Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/c04c781d02a39f3eb9aa7608d06de7e793d1ae64"
        },
        "date": 1796290602564,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4752603200,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 513590479,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8637727793,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 6660904483,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14753960327,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 373532058,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 4401768340,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 145795680,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 185526805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 1170997046,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 510535722,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1978717729,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1759.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 429.1105527638191,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 108.28860489882854,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":939,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 28.54070351758794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 2.026,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.313,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 20.264794383149447,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 45.75631951466127,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 41.27144298688194,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 6.034,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 27.78291457286432,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 62.83469387755102,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 47.75708502024292,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 190858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 129166,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 168883,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 20482899,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1530478,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 218785,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 115199,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 50172862,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 504015,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 7478485,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 416701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 1946727,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 224396,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2231919,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 2759287,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 628939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 370468,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 436001,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3249999,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 640603,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 1031769,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 1331896,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2894701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 576057,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 4816961,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 286905,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4638917,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 659213,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 348164,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 224153,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1829363,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 516906,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 819937,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 246500,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 1137592,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 230523,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 717962,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1521001,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 1243931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 943621,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 1300454,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 424.3718592964824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 10430,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 21072,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 378.46078431372547,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":204,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 73.87461459403906,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":973,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4627,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 290.7226277372263,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":274,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 475.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 925.32,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":25,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 871.9272727272727,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":55,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 664.2098765432099,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":162,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 29.34572864321608,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 24.045180722891565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 26.099497487437187,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 23.76104417670683,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 48.56926188068756,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 24.41867469879518,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 42.19878910191726,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 17.54809619238477,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 24.730923694779115,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 24.495983935742974,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 24.772088353413654,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 266.0828220858896,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":326,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 26541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 415.425,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":200,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 290.82156133828994,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":269,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 974.6428571428571,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":14,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 6486.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 178.2170868347339,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":714,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 18841,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 311.1784232365145,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":241,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 2184.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 59.20264765784114,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":982,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 872.9433962264151,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":53,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 2114.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 595.8563829787234,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":188,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 284.251677852349,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":298,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 629.5621301775147,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":169,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 96.51214361140444,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":947,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 339.6589861751152,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":217,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 3099,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 331.04072398190044,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":221,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 955.3157894736842,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":19,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 7237.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 873.9272727272727,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":55,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 12527,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3185.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1241820,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 7971992,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2874183,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 19569477,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 60313870,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 2571854,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 7013162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 6211308,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 17513962,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1453385,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2870342,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 189360,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 12629173,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 1744069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 2176896255,
            "unit": "ns",
            "extra": "gctime=0\nmemory=26174720\nallocs=66519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 139944902,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1677224\nallocs=4259\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 139243984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1714256\nallocs=4362\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3596.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3948.8571428571427,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2588,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 74805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3503.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 28212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 3236.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 63833282,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1585560\nallocs=4291\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2438.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 7822,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":3,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 73325811,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1602888\nallocs=4305\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 12539012,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 863929,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 810075,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 1089805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14576978,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 679910,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 11238650,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 509350,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 1119439,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 275008,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 979945,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1184357,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "706b2af6ba3e04e18a9bfce7139cc1749ad209ea",
          "message": "Contact propagator: bounded pair action for links of any length, and a guard on negative weight (#83)\n\n- Contact table: divide out the free Gaussian exactly, and reject tables with too much negative weight\n- Test the contact propagator against an independent quadrature and the trapped-pair levels\n- Contact guard on its own grid in units of sqrt(sigma), its bias documented, and the interaction range below L/2",
          "timestamp": "2026-12-03T09:17:02Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/706b2af6ba3e04e18a9bfce7139cc1749ad209ea"
        },
        "date": 1796290985716,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4172945462,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 324885354,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6015878350,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 4512490721,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 10309595783,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 269947201,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 3036142159,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 111557684,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 117794364,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 818369351,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 334727786,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1350180076,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1151.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 332.5147058823529,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":272,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 66.47701736465781,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":979,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator2D",
            "value": 19.111334002006018,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicPair",
            "value": 1.93,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 3.106,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 10.686686686686686,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 24.94277108433735,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 31.281690140845072,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 4.299,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 15.526052104208416,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 37.45967741935484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 37.21975806451613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 101471,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 75099,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 106286,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 11776416,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1004576,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 141833,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 70483,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 33790463,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 328822,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 5232509,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 285603,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 1381208,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 156117,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1452766,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1093036,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 443832,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 226754,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 210964,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2515877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 435400,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 730068,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 936924,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 1975511,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 343405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 3470604,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 177853,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 3359771,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 403629,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 231890,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 152812,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1211250,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 313701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 543253,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 157671,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 765244,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 141979,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 445149,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 773706,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 515175,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 572208,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 544635,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 251.3929539295393,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":369,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6841,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 12927,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 223.99163179916317,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":478,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 48.04448938321537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4801,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 86.47762747138397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":961,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 265.8698412698413,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":315,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 571.4043715846994,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":183,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 600.9435028248588,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":177,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 472.4591836734694,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 21.562688064192578,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 14.920841683366733,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 17.981945837512537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 16.240480961923847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 30.059356136820927,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 15.302605210420841,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 29.168844221105527,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 14.380761523046091,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 16.352705410821642,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 16.939879759519037,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 17.89669007021063,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 178.12056737588654,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":705,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 20504,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 255.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":352,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 185.9984984984985,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":666,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 595.8516483516484,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":182,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4213.428571428572,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 109.7524219590958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":929,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 10948,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 226.90405117270788,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":469,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 1420,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 37.43346774193548,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 549.4224598930481,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":187,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 951.6086956521739,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":23,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 335.9683257918552,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":221,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 169.5898123324397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":746,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 383.23152709359607,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":203,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 61.90102040816326,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 208.2054054054054,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":555,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 2069.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 208.4036036036036,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":555,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 684.0564971751412,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":177,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 5233,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 550.1122994652407,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":187,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 7955.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2075.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 788590,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 5828197,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 1828378,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=16",
            "value": 14105758,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=32",
            "value": 41570856,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=4",
            "value": 1761617,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction2D/N=8",
            "value": 4796858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=16",
            "value": 4373302,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=32",
            "value": 12391588,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=4",
            "value": 1023139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicPair/N=8",
            "value": 2019642,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 157684,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 10742404,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 1470226,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 349942657,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10565616\nallocs=27878\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 97862424,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3220912\nallocs=8888\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 97942023,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3257944\nallocs=8991\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 2103,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 2298.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 1490.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 41606,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 1886.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 16624,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 1882,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 122723954,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4321816\nallocs=11858\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 1417.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 4299.142857142857,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 123387690,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4299656\nallocs=11731\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 8591809,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 602255,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 552880,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 716163,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 9910826,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 429579,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 7930154,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 329397,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 869715,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 175060,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 674246,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 949563,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "57bf000b7dab8670b79e8a6ccb36d86bedbd4e2a",
          "message": "API names: interaction types, acceptance rate, lattice angles and the yes/no declarations (#89)\n\n- API names: interaction types, acceptance rate, lattice angles, has_ and is_ declarations",
          "timestamp": "2026-12-03T09:17:03Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/57bf000b7dab8670b79e8a6ccb36d86bedbd4e2a"
        },
        "date": 1796291459602,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 6305273674,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 533956988,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8320270710,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 6386868357,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14328803009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 385740958,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 4482495543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 143556313,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 176336233,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 1188232536,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 515304283,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1959006450,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1824.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 450.0304568527919,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":197,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 106.61022364217253,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":939,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator",
            "value": 31.163983903420522,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicInteraction",
            "value": 3.085,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 5.86,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 24.694779116465863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 53.206091370558376,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.888888888888886,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 7.09009009009009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 29.974849094567404,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 65.37282941777323,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":979,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 48.42004048582996,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 182792,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 141314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 188251,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 19777147,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1575161,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 195966,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 110576,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 51860172,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 516644,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 7720225,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 426716,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 2147451,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 222585,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2362701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1718328,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 702662,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 404805,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 361105,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3498632,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 659962,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 996110,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 1249883,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 3035467,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 582858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 4538754,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 300491,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 5374579,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 710506,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 366835,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 230159,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1875733,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 572779,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 837153,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 249706,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 1238162,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 238495,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 778864,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1260314,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 888098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 1026637,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 950084,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 448.0050505050505,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":198,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 10409,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 23814,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 387.50251256281405,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 103.24920127795527,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":939,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 7489,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 322.32758620689657,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":232,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 500.6735751295337,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":193,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 1184.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 1667.1,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 1278.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 30.267605633802816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 18.67101303911735,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 22.6425702811245,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 19.022066198595788,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 50.70314083080041,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":987,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 18.00802407221665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 45.55510616784631,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 17.8687374749499,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 20.841524573721163,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 20.921765295887663,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 22.542168674698797,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 345.04587155963304,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":218,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 28583,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 468.68367346938777,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 279.736301369863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":292,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 1055,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5886,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 207.49464285714285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":560,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 21911,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 334.72522522522524,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":222,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 2082.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 62.56530612244898,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 994.5454545454545,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":11,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1482.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 585.3089887640449,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":178,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 290.1544401544402,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":259,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 648.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":166,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 105.37246531483459,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":937,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 322.9004329004329,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":231,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 3446.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 311.16597510373447,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":241,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 922,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":34,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 6568.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 1005.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 13465,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3547.875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1294597,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 8380597,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 3004911,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=16",
            "value": 22012459,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=32",
            "value": 73782029,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=4",
            "value": 2854189,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=8",
            "value": 7793271,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=16",
            "value": 6683850,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=32",
            "value": 18987611,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=4",
            "value": 1493188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=8",
            "value": 2993188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 105366,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 5157539,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 762323,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 551329927,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10565616\nallocs=27878\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 152210063,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3220912\nallocs=8888\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 152546630,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3257944\nallocs=8991\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3707,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3529.125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2447.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 78557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3065.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 30497,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 2934.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 192140856,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4321816\nallocs=11858\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2115.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 6835.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 193948161,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4299656\nallocs=11731\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 13562325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 908616,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 768115,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 1087060,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14619309,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 721407,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 11417674,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 509672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 1114492,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 270375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 1034603,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1380499,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "49c86d55d79b9261725f3c235869b501c064812c",
          "message": "The trim check records a short file; the test suite has its own environment (#96)\n\nmake trim recorded the public calls of the whole test suite, which TrimTrace runs\nwith inference off for test code: 29 minutes on CI, and longer with every test\nthat loops. It now records test/trim/public_calls.jl, which takes every shared\nworkload and every accepted combination of potential, interaction and action\nthrough every public entry point: 810 signatures in 82 s locally, where the suite\ngave 492. The test runner loses the branch that existed for the traced run.\n\nThe gate packages (JET, Aqua, StrictMode, ...) move from the suite's environment\nto test/quality in the same workspace, so a test job with a stale cache no longer\ncompiles 65 packages before its first test.",
          "timestamp": "2026-12-03T10:12:18Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/49c86d55d79b9261725f3c235869b501c064812c"
        },
        "date": 1796293163121,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4692953561,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 387759647,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6316637355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 5018389180,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 11633009931,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 287494258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 3463070753,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 112533189,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 137304223,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 937311998,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 381462819,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1544170671,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 332.9078947368421,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":228,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 82.3646694214876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator",
            "value": 24.393574297188756,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicInteraction",
            "value": 2.704,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.056,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 17.46993987975952,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 40.13017154389505,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 37.65725806451613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 4.877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 23.22690763052209,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 52.11776649746193,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 42.37676767676768,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 132317,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 100820,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 137765,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 13782445,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1174900,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 144626,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 79648,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 41611100,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 398644,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 5702874,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 340738,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 1597049,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 189822,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1734554,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1265465,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 476500,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 287948,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 264354,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2700813,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 461547,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 737989,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 949575,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2425863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 428038,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 3570389,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 217544,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4095720,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 492874,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 251775,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 161861,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1485963,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 399044,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 550460,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 179387,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 889755,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 165146,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 542358,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 911017,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 681174,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 727653,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 714784,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 300.8392156862745,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":255,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6774,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 17015,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 312.35714285714283,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":238,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 62.69489795918367,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4403.714285714285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 172.361673414305,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":741,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 437.82828282828285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":198,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 802.065934065934,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":91,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 920.2058823529412,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":34,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 1380.2297297297298,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":148,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 28.373869346733667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.661322645290582,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 21.074222668004012,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 18.53259779338014,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 44.98585858585859,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.450901803607213,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 38.62600806451613,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 17.109218436873746,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 19.607823470411233,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 19.567703109327983,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 21.10431293881645,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 237.5647921760391,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":409,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 20040,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 316.2330508474576,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":236,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 202.35254237288135,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":590,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 816.1046511627907,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":86,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4383.714285714285,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 138.002331002331,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":858,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 15463,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 273.6196721311475,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":305,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 1566.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 45.649140546006066,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 683.1324503311258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":151,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1060.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 416.3969849246231,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 210.29345794392523,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":535,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 571.7158469945355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":183,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 79.63223140495867,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 248.17941952506595,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":379,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 2686.222222222222,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 247.25848563968668,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":383,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 737.2777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":126,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 5249.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 683.2649006622516,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":151,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 9624,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2468.1111111111113,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 933709,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 7279160,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2212132,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=16",
            "value": 17051401,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=32",
            "value": 50739379,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=4",
            "value": 2101009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=8",
            "value": 5831570,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=16",
            "value": 4838442,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=32",
            "value": 13637070,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=4",
            "value": 1083202,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=8",
            "value": 2225824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 94851,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 4913284,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 714884,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 413904159,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10565616\nallocs=27878\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 115835212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3220912\nallocs=8888\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 116198071,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3257944\nallocs=8991\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3209.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3337.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2255.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 62363,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3103.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 23114,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 3093.4444444444443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 146140438,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4321816\nallocs=11858\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2220.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 6403.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 148923169,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4299656\nallocs=11731\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9837562,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 628306,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 546714,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 811409,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 11889437,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 513776,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 8961306,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 392565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 758169,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 195451,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 706592,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 971928,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "e25c0a49f2124703c4d4dfb90a4dd7ce5eef6794",
          "message": "to_sector! and is_applicable: the sector helpers become public API (#94)\n\n* to_sector! and is_applicable: the sector helpers of the workloads are public API\n\nto_sector!(s, moves, target) runs the chain with frozen sizes until it is in a\nsector; is_applicable(move, sector) declares where a move acts and replaces the\ninternal applicable(move, s). Both had been helpers of the workloads that restated\nwhat the driver knows.\n\n* The trim check records to_sector! and is_applicable",
          "timestamp": "2026-12-03T10:23:13Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/e25c0a49f2124703c4d4dfb90a4dd7ce5eef6794"
        },
        "date": 1796293818346,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 4732418788,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 390115339,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 6377707321,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 5229123686,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 11610213058,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 289088579,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 3469402675,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 117947945,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 141543440,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 941649705,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 381560075,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1544102568,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1362,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 333.2888888888889,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":225,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 82.32128099173553,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator",
            "value": 24.322289156626507,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicInteraction",
            "value": 2.433,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 4.055,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 17.349699398797597,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 40.129162462159435,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":991,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 37.797379032258064,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 4.877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 23.698795180722893,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 52.87918781725888,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 42.263636363636365,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 133005,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 101730,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 139565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 13788252,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1189064,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 144672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 80258,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 41698602,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 401939,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 5795139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 355301,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 1597483,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 190340,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 1752390,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1279647,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 481897,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 282044,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 269766,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 2713069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 460095,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 736930,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 947991,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 2426880,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 429140,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 3572729,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 217819,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 4124419,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 523417,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 263066,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 176880,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1538005,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 412665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 564498,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 189768,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 890406,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 173595,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 581623,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 919028,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 692305,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 742109,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 727107,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 283.8900709219858,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":282,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 6667.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 17175,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 313.9531914893617,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":235,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 62.6530612244898,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 4363.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 173.1316146540027,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":737,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 467.7755102040816,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":196,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 802.6543209876543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":81,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 923.84375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":32,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 692.3648648648649,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":148,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 28.604020100502513,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":995,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 17.96088264794383,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 21.124373119358076,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 18.49247743229689,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 44.02424242424242,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 17.661322645290582,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 39.08971774193548,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":992,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 17.21943887775551,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 19.606820461384153,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 20.470411233701103,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 21.004012036108325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 237.65544041450778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":386,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 20160,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 317.3888888888889,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":234,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 200.91596638655463,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":595,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 808.6279069767442,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":86,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 4383.571428571428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 138.205574912892,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":861,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 15503,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 273.35081967213114,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":305,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 1574.3,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 45.68857431749242,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 682.6778523489933,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":149,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1088.6,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 420.1608040201005,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":199,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 210.0880733944954,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":545,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 588.3497267759562,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":183,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 81.73140495867769,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":968,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 239.0071942446043,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":417,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 2689.4444444444443,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 238.0695443645084,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":417,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 736.7851239669421,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":121,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 5232.666666666667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 683.384105960265,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":151,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 9594,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 2465.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 952447,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 6900260,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2190433,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=16",
            "value": 17347541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=32",
            "value": 51252547,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=4",
            "value": 2130425,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=8",
            "value": 5842478,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=16",
            "value": 4815092,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=32",
            "value": 14112838,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=4",
            "value": 1099863,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=8",
            "value": 2246204,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 95070,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 4911683,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 713616,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 417984751,
            "unit": "ns",
            "extra": "gctime=0\nmemory=10565616\nallocs=27878\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 117821699,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3220912\nallocs=8888\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 116265544,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3257944\nallocs=8991\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3272.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3297.375,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2483.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 61701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3222.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 22773,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 3393.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 145898225,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4321816\nallocs=11858\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2292.3333333333335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 6475.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 147569985,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4299656\nallocs=11731\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 9846770,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 629683,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 547763,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 809047,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 11872611,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 514685,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 8940781,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 397062,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 760875,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 196579,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 705084,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1000587,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "a81dc250ca9e5a10419bc4561d0f497ca9067b1c",
          "message": "Tests: exact references and contact tables without wasted work (#97)\n\nThe contact table integrates T and its σ-derivative as the real and imaginary\nparts of one complex quadrature, so every node evaluates the four Bessel\nfunctions once instead of twice: table construction is 1.8 times faster.\nThe tolerance bounds the modulus of the error, so T stays resolved to atol and\n∂T/∂σ to atol/σ, as documented. Table entries move by up to 5e-9 in R and\n6e-8 in σ ∂R/∂σ, inside the documented error 1e-4 rtol exp(s/4σ) of R.\n\nGolden re-recorded: the energies of the three contact workloads\n(contact_N8_M20, worm_contact_N4_M12, takahashi_worm_contact_N4_M8) change by\n1e-12 to 4e-12 relative, through ∂R/∂σ in the estimator. Every chain file,\ncontact chains included, is unchanged.\n\nTest side, no change to any step count, replica, seed or tolerance:\n- the two-coordinate transfer matrices raise T = D (k ⊗ k) D to a power by\n  products with one coordinate's link at a time, O(n⁵) instead of O(n⁶), in\n  one shared helper (test/helpers/torus_links.jl) that also replaces three\n  copies of the grid and link code;\n- traces and densities are Frobenius and column products, not element-wise\n  temporaries;\n- coordinate_chains multiplies with BLAS and precomputes its weight matrices;\n- references evaluated in several test sets are computed once, and the\n  contact table of the Takahashi-Imada pair is prepared once for both actions;\n- the lattice grids of the Takahashi-Imada references are those each M needs,\n  with the measured convergence stated;\n- the link scan of the contact table runs in a function, and the s-wave\n  levels fill only the triangle that Symmetric reads.",
          "timestamp": "2026-12-03T10:28:21Z",
          "url": "https://github.com/oameye/PIMC.jl/commit/a81dc250ca9e5a10419bc4561d0f497ca9067b1c"
        },
        "date": 1796294299414,
        "tool": "julia",
        "benches": [
          {
            "name": "Efficiency/Energy to 1 %/contact_N8_M20",
            "value": 6331292006,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/defaults_N3_M12",
            "value": 534389989,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/free_N4_M16",
            "value": 8320645711,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/images_N3_M4",
            "value": 6383843528,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/lattice_N16_M100",
            "value": 14507045287,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/pair_N2_M10",
            "value": 384734012,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_lattice_N16_M25",
            "value": 4500400223,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/takahashi_trap_N2_M8",
            "value": 144240460,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %/trap_N1_M10",
            "value": 175516490,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/takahashi_worm_contact_N4_M8",
            "value": 1186436350,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_N4_M16",
            "value": 517149903,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Efficiency/Energy to 1 %, worm moves/worm_contact_N4_M12",
            "value": 1966603563,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":3,\"seconds\":30,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=128",
            "value": 1865.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=32",
            "value": 439.8636363636364,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":198,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/levy_bridge!/points=8",
            "value": 105.2176220806794,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":942,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/ContactPropagator",
            "value": 31.314889336016098,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/pair_action/HarmonicInteraction",
            "value": 2.775,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/HarmonicTrap",
            "value": 5.249,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1000,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice",
            "value": 24.704819277108435,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, ring lattice n=25",
            "value": 53.20710659898477,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":985,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential/OpticalLattice, three beams (full sum)",
            "value": 42.87777777777778,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":990,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/HarmonicTrap",
            "value": 7.09009009009009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":999,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice",
            "value": 30.428571428571427,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, ring lattice n=25",
            "value": 65.76687116564418,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":978,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Kernels/potential_and_gradient!/OpticalLattice, three beams (full sum)",
            "value": 48.58198380566802,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":988,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/takahashi_worm_contact_N4_M8",
            "value": 183643,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_N4_M16",
            "value": 144229,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/AdvanceRecede/worm_contact_N4_M12",
            "value": 185938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/contact_N8_M20",
            "value": 19753064,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/defaults_N3_M12",
            "value": 1560335,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/free_N4_M16",
            "value": 196147,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/images_N3_M4",
            "value": 111048,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/lattice_N16_M100",
            "value": 51806869,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/pair_N2_M10",
            "value": 509812,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_lattice_N16_M25",
            "value": 7737526,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_trap_N2_M8",
            "value": 426127,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/takahashi_worm_contact_N4_M8",
            "value": 2151720,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/trap_N1_M10",
            "value": 223197,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_N4_M16",
            "value": 2334212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Displace/worm_contact_N4_M12",
            "value": 1705987,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/takahashi_worm_contact_N4_M8",
            "value": 705689,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_N4_M16",
            "value": 416558,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/OpenClose/worm_contact_N4_M12",
            "value": 362827,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/contact_N8_M20",
            "value": 3514166,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/defaults_N3_M12",
            "value": 665733,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/free_N4_M16",
            "value": 994917,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/images_N3_M4",
            "value": 1248219,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/lattice_N16_M100",
            "value": 3058043,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/pair_N2_M10",
            "value": 586675,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_lattice_N16_M25",
            "value": 4535004,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Permute/takahashi_trap_N2_M8",
            "value": 303848,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/contact_N8_M20",
            "value": 5336804,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/defaults_N3_M12",
            "value": 713353,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/free_N4_M16",
            "value": 359042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/images_N3_M4",
            "value": 228587,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/lattice_N16_M100",
            "value": 1883399,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/pair_N2_M10",
            "value": 568141,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_lattice_N16_M25",
            "value": 838156,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_trap_N2_M8",
            "value": 248725,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/takahashi_worm_contact_N4_M8",
            "value": 1235348,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/trap_N1_M10",
            "value": 238847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_N4_M16",
            "value": 788002,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Reshape/worm_contact_N4_M12",
            "value": 1248766,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/takahashi_worm_contact_N4_M8",
            "value": 900422,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_N4_M16",
            "value": 1015488,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Moves/Swap/worm_contact_N4_M12",
            "value": 948993,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/free_N4_M16",
            "value": 467.8781725888325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":197,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/lattice_N16_M100",
            "value": 9808,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_lattice_N16_M25",
            "value": 24075,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/takahashi_trap_N2_M8",
            "value": 406.7970297029703,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":202,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/Density/trap_N1_M10",
            "value": 103.96924708377519,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":943,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/contact_N8_M20",
            "value": 7383.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/pair_N2_M10",
            "value": 323.2227074235808,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":229,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_trap_N2_M8",
            "value": 513.2552083333334,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":192,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/takahashi_worm_contact_N4_M8",
            "value": 1172.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_N4_M16",
            "value": 1718.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PairDistance/worm_contact_N4_M12",
            "value": 1271.4,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/contact_N8_M20",
            "value": 30.509054325955734,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":994,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/defaults_N3_M12",
            "value": 19.474423269809428,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/free_N4_M16",
            "value": 23.839357429718877,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/images_N3_M4",
            "value": 19.746238716148444,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/lattice_N16_M100",
            "value": 51.2920892494929,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":986,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/pair_N2_M10",
            "value": 18.028084252758276,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_lattice_N16_M25",
            "value": 45.80788675429727,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":989,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_trap_N2_M8",
            "value": 17.196392785571142,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":998,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/takahashi_worm_contact_N4_M8",
            "value": 20.430290872617853,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_N4_M16",
            "value": 20.831494483450353,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":997,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/PermutationCycles/worm_contact_N4_M12",
            "value": 23.58835341365462,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":996,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/RotationalSuperfluidFraction/pair_N2_M10",
            "value": 344.9074074074074,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":216,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/contact_N8_M20",
            "value": 28884,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/defaults_N3_M12",
            "value": 469.42487046632124,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":193,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/free_N4_M16",
            "value": 278.18835616438355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":292,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/images_N3_M4",
            "value": 1042.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/lattice_N16_M100",
            "value": 5911,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":6,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/pair_N2_M10",
            "value": 206.08318584070796,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":565,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_lattice_N16_M25",
            "value": 22042,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_trap_N2_M8",
            "value": 348.9773755656109,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":221,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/takahashi_worm_contact_N4_M8",
            "value": 2090.5555555555557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/trap_N1_M10",
            "value": 62.371428571428574,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":980,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_N4_M16",
            "value": 993.8,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/ThermodynamicEnergy/worm_contact_N4_M12",
            "value": 1488.7,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/defaults_N3_M12",
            "value": 583.8448275862069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":174,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/pair_N2_M10",
            "value": 289.43173431734317,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":271,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/takahashi_trap_N2_M8",
            "value": 651.339393939394,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":165,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/VirialEnergy/trap_N1_M10",
            "value": 104.8495197438634,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":937,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/free_N4_M16",
            "value": 322.76623376623377,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":231,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingNumber/images_N3_M4",
            "value": 3447.625,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/free_N4_M16",
            "value": 311.8481012658228,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":237,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/images_N3_M4",
            "value": 919.1714285714286,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":35,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Observables/WindingSuperfluidFraction/lattice_N16_M100",
            "value": 6550.2,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":5,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=16",
            "value": 1002.9,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":10,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=256",
            "value": 13495,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, ThermodynamicEnergy/M=64",
            "value": 3537.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=16",
            "value": 1287466,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=256",
            "value": 8182009,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Beads, sweep/M=64",
            "value": 2927561,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=16",
            "value": 22016094,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=32",
            "value": 75133429,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=4",
            "value": 2865904,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, ContactInteraction/N=8",
            "value": 7844347,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=16",
            "value": 6638003,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=32",
            "value": 18844950,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=4",
            "value": 1515051,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, HarmonicInteraction/N=8",
            "value": 2975109,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=16",
            "value": 105557,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=256",
            "value": 5167837,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Scaling/Particles, WindingNumber/N=64",
            "value": 764840,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=128",
            "value": 324778463,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6798880\nallocs=14034\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/Contact propagator table/ngrid=32",
            "value": 89874040,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2108128\nallocs=4519\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/contact_N8_M20",
            "value": 89825743,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2145160\nallocs=4622\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/defaults_N3_M12",
            "value": 3732,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12096\nallocs=98\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/free_N4_M16",
            "value": 3533.714285714286,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18136\nallocs=119\nparams={\"evals\":7,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/images_N3_M4",
            "value": 2466.8888888888887,
            "unit": "ns",
            "extra": "gctime=0\nmemory=11552\nallocs=115\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/lattice_N16_M100",
            "value": 77194,
            "unit": "ns",
            "extra": "gctime=0\nmemory=80304\nallocs=133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/pair_N2_M10",
            "value": 3095.75,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18816\nallocs=140\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_lattice_N16_M25",
            "value": 30537,
            "unit": "ns",
            "extra": "gctime=0\nmemory=32048\nallocs=122\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_trap_N2_M8",
            "value": 3009.25,
            "unit": "ns",
            "extra": "gctime=0\nmemory=20104\nallocs=111\nparams={\"evals\":8,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/takahashi_worm_contact_N4_M8",
            "value": 112511645,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2794952\nallocs=6050\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/trap_N1_M10",
            "value": 2081.6666666666665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=15592\nallocs=86\nparams={\"evals\":9,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_N4_M16",
            "value": 7005.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33624\nallocs=108\nparams={\"evals\":4,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Setup/System/worm_contact_N4_M12",
            "value": 112368527,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2777288\nallocs=5983\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/contact_N8_M20",
            "value": 13606754,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/defaults_N3_M12",
            "value": 905231,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/free_N4_M16",
            "value": 771081,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/images_N3_M4",
            "value": 1086079,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/lattice_N16_M100",
            "value": 14719013,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/pair_N2_M10",
            "value": 718965,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_lattice_N16_M25",
            "value": 11455665,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_trap_N2_M8",
            "value": 511896,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/takahashi_worm_contact_N4_M8",
            "value": 1112589,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/trap_N1_M10",
            "value": 271789,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_N4_M16",
            "value": 1019254,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sweeps/Moves and observables/worm_contact_N4_M12",
            "value": 1378596,
            "unit": "ns",
            "extra": "gctime=0\nmemory=0\nallocs=0\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":1,\"time_tolerance\":0.05}"
          }
        ]
      }
    ]
  }
}