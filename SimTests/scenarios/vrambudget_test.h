#pragma once

// `SimTests.exe vrambudget` — the VRAM budget gates (orchestration/init/
// vram_budget.h): the capacity-from-budget arithmetic (one layer fits more
// slots than two), the init refusal with numbers, a world sized BY the budget
// staying under it while the camera pans across page boundaries (the exact
// ledger vs the estimate), and the graphics-step refusal. PASS = all gates.
bool RunVramBudgetTest();
