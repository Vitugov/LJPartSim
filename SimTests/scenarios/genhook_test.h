#pragma once

// `SimTests.exe genhook` — standalone InfiniteGpuWorld test of the
// DomainContentProvider per-domain generation hook. No SimAPI / physics: a
// private opaque content type + a test provider whose generate_domains stamps
// position-derived values on the load thread. Verifies:
//   1) every first-created active domain carries the stamp of ITS position;
//   2) fly-away-and-return restores the PAGED content instead of re-generating
//      (the per-batch generation counter must be preserved).
bool RunGenHookSmoke();
