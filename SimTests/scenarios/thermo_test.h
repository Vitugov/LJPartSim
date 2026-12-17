#pragma once

// `SimTests.exe thermo [soakSecs=60]` — F5 acceptance: zone stamps, the
// temperature scale + readback, heat-up/cool-down convergence, bulk-flow
// preservation (F5-R4), brush rate-independence, force hand, and a convection
// soak (hot floor + cold ceiling + gravity, >= soakSecs wall-clock).
bool RunThermoAcceptance(int soakSecs);
