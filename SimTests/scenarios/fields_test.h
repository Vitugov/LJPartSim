#pragma once

// F11/F12 field module test modes (SimTests dispatch lives in kernel.cu):
//   fieldcore — Core-2 directed test: two point sources in a const-active
//               zone; the sampled E must match the host-recomputed discrete
//               convolution (CIC splat -> kernel table -> bilinear sample)
//               and one update's velocity delta must equal the applied
//               cached acceleration. Also the §3.5 self-force check.
int RunFieldCoreTest();
