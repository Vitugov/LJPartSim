#include "scenarios/rebuildproto_test.h"

#include <iostream>
#include <vector>
#include <algorithm>
#include <initializer_list>
#include <cstdint>
// Sans-IO rebuild machine for the host-only rebuildproto unit test.
#include "rebuild_protocol.h"
#include "harness.h"

// ============================================================================
// Directed scenarios assert the exact COMMAND ORDER (the pump contract) and
// ticket outcomes; a fixed-seed fuzz loop then checks the invariants over
// random interleavings:
//   - tickets are strictly monotone; each terminates exactly once
//     (applied / superseded / consumed-no-op / consumed-rejected — no retries);
//   - ComputeDeltas is emitted only while NOT in flight (single-flight);
//   - a deferred ApplySwap is preceded by JoinLoad of the same flight;
//   - NotifySwapApplied only right after an APPLIED swap, and AFTER
//     StartStorageUpdate when the same iteration starts one;
//   - phase B and phase C may chain in ONE iteration (no transition lag).
// ============================================================================

namespace rebuildproto_test {

    using igw::RebuildProtocol;
    using Cmd = igw::RebuildProtocol::Command;

    // Run one owner iteration; record the command sequence. Scripted responses:
    // deltas report + swap results (consumed in order of ApplySwap commands).
    struct IterationScript {
        RebuildProtocol::DeltasReport deltas;
        std::vector<bool> swap_results;
        bool const_pending = false;
        bool prefetch_done = false;
    };

    static std::vector<Cmd> run_iteration(RebuildProtocol& p, IterationScript s) {
        std::vector<Cmd> seq;
        size_t swap_i = 0;
        p.begin(s.prefetch_done, s.const_pending);
        for (int guard = 0; guard < 32; ++guard) {
            const Cmd c = p.next();
            if (c == Cmd::Done) break;
            seq.push_back(c);
            if (c == Cmd::ComputeDeltas) p.on_deltas(s.deltas);
            if (c == Cmd::ApplySwap) {
                const bool ok = swap_i < s.swap_results.size() ? s.swap_results[swap_i++] : true;
                p.on_swap_result(ok);
            }
        }
        return seq;
    }

    static bool expect_seq(const char* name, const std::vector<Cmd>& got, std::initializer_list<Cmd> want) {
        if (got.size() == want.size() && std::equal(got.begin(), got.end(), want.begin())) return true;
        std::cerr << "  [" << name << "] command sequence mismatch (got " << got.size() << " cmds: ";
        for (Cmd c : got) std::cerr << static_cast<int>(c) << " ";
        std::cerr << ")\n";
        return false;
    }
}

bool RunRebuildProtoTest() {
    std::cout << "\n=== RebuildProtocol Unit Test (sans-IO, host only) ===" << std::endl;
    using namespace rebuildproto_test;
    using DR = RebuildProtocol::DeltasReport;
    bool ok = true;

    // -- 1. Initial teleport: deferred swap over three iterations ------------
    {
        RebuildProtocol p;
        const uint64_t t1 = p.on_target();
        ok &= CHECK((t1 == 1), "[teleport] first ticket != 1");
        auto s1 = run_iteration(p, { DR{true, false, true}, {}, false, false });
        ok &= expect_seq("teleport.start", s1, { Cmd::ComputeDeltas, Cmd::StartStorageUpdate });
        ok &= CHECK(p.in_flight(), "[teleport] not in flight after deferred start");
        ok &= CHECK((p.applied_ticket() == 0), "[teleport] applied before load done");
        auto s2 = run_iteration(p, { DR{}, {}, false, false });   // load not done yet
        ok &= expect_seq("teleport.wait", s2, {});
        auto s3 = run_iteration(p, { DR{}, {true}, false, true }); // load done -> join+swap+notify
        ok &= expect_seq("teleport.finish", s3, { Cmd::JoinLoad, Cmd::ApplySwap, Cmd::NotifySwapApplied });
        ok &= CHECK((p.applied_ticket() == t1), "[teleport] wrong applied ticket");
        ok &= CHECK(!p.in_flight(), "[teleport] still in flight");
    }

    // -- 2. Fast-path pan: swap -> storage -> notify, ONE iteration ----------
    {
        RebuildProtocol p;
        const uint64_t t = p.on_target();
        auto s = run_iteration(p, { DR{true, true, true}, {true}, false, false });
        ok &= expect_seq("fastpath", s,
            { Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::StartStorageUpdate, Cmd::NotifySwapApplied });
        ok &= CHECK((p.applied_ticket() == t), "[fastpath] wrong applied ticket");
        ok &= CHECK(p.in_flight(), "[fastpath] prefetch flight not started");
    }

    // -- 3. B->C chain in ONE iteration (no transition lag) ------------------
    {
        RebuildProtocol p;
        const uint64_t t1 = p.on_target();
        run_iteration(p, { DR{true, false, true}, {}, false, false });   // deferred flight
        const uint64_t t2 = p.on_target();                                // new target mid-flight
        auto s = run_iteration(p, { DR{true, true, true}, {true, true}, false, true });
        ok &= expect_seq("chainBC", s,
            { Cmd::JoinLoad, Cmd::ApplySwap, Cmd::NotifySwapApplied,          // phase B (t1)
              Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::StartStorageUpdate,    // phase C (t2)
              Cmd::NotifySwapApplied });
        ok &= CHECK((t2 > t1), "[chainBC] tickets not monotone");
        ok &= CHECK((p.applied_ticket() == t2), "[chainBC] applied != latest");
    }

    // -- 4. Rejected DEFERRED swap: consumed-without-applied, no notify, no retry
    {
        RebuildProtocol p;
        p.on_target();
        run_iteration(p, { DR{true, false, true}, {}, false, false });
        auto s = run_iteration(p, { DR{}, {false}, false, true });        // swap rejected
        ok &= expect_seq("rejectB", s, { Cmd::JoinLoad, Cmd::ApplySwap });
        ok &= CHECK((p.applied_ticket() == 0), "[rejectB] rejected swap reported applied");
        ok &= CHECK(!p.pending(false), "[rejectB] rejected ticket still pending (retry!)");
        auto s2 = run_iteration(p, { DR{}, {}, false, false });           // nothing left to do
        ok &= expect_seq("rejectB.noretry", s2, {});
    }

    // -- 5. Rejected FAST-PATH swap with storage changes: storage still runs,
    //       no notify ---------------------------------------------------------
    {
        RebuildProtocol p;
        p.on_target();
        auto s = run_iteration(p, { DR{true, true, true}, {false}, false, false });
        ok &= expect_seq("rejectC", s, { Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::StartStorageUpdate });
        ok &= CHECK((p.applied_ticket() == 0), "[rejectC] rejected swap reported applied");
    }

    // -- 6. Latest-wins: an unstarted target is superseded --------------------
    {
        RebuildProtocol p;
        p.on_target();                       // t1: superseded before any iteration
        const uint64_t t2 = p.on_target();
        auto s = run_iteration(p, { DR{true, true, false}, {true}, false, false });
        ok &= expect_seq("latestwins", s, { Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::NotifySwapApplied });
        ok &= CHECK((p.applied_ticket() == t2), "[latestwins] applied != latest ticket");
    }

    // -- 7. Const-only rebuild: starts with NO camera target ------------------
    {
        RebuildProtocol p;
        ok &= CHECK(p.pending(true), "[constonly] pending() blind to staged const (owner would sleep!)");
        auto s = run_iteration(p, { DR{true, true, false}, {true}, /*const_pending=*/true, false });
        ok &= expect_seq("constonly", s, { Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::NotifySwapApplied });
    }

    // -- 8. No-changes early exit: ticket consumed as a no-op -----------------
    {
        RebuildProtocol p;
        p.on_target();
        auto s = run_iteration(p, { DR{false, false, false}, {}, false, false });
        ok &= expect_seq("nochanges", s, { Cmd::ComputeDeltas });
        ok &= CHECK(!p.pending(false), "[nochanges] no-op ticket still pending");
        ok &= CHECK((p.applied_ticket() == 0), "[nochanges] no-op reported applied");
    }

    // -- 9. Forced swap: not resident, but nothing to load --------------------
    {
        RebuildProtocol p;
        p.on_target();
        auto s = run_iteration(p, { DR{true, false, false}, {true}, false, false });
        ok &= expect_seq("forced", s, { Cmd::ComputeDeltas, Cmd::ApplySwap, Cmd::NotifySwapApplied });
        ok &= CHECK(!p.in_flight(), "[forced] flight started with no storage changes");
    }

    if (ok) std::cout << "  directed scenarios: OK" << std::endl;

    // -- 10. Fixed-seed fuzz: invariants over random interleavings ------------
    {
        RebuildProtocol p;
        uint32_t rng = 0xC0FFEE01u;
        auto rnd = [&rng](uint32_t mod) { rng = rng * 1664525u + 1013904223u; return (rng >> 16) % mod; };

        uint64_t last_ticket = 0;
        bool prev_was_applied_swap = false;
        bool storage_started_this_iter = false;
        int violations = 0;

        for (int iter = 0; iter < 20000 && violations == 0; ++iter) {
            if (rnd(3) == 0) {
                const uint64_t t = p.on_target();
                if (t <= last_ticket) { std::cerr << "  [fuzz] ticket not monotone\n"; ++violations; }
                last_ticket = t;
            }
            const bool const_pending = rnd(5) == 0;
            const bool prefetch_done = p.in_flight() && rnd(2) == 0;
            const bool was_in_flight = p.in_flight();

            p.begin(prefetch_done, const_pending);
            bool joined = false;
            prev_was_applied_swap = false;
            storage_started_this_iter = false;
            for (int guard = 0; guard < 32; ++guard) {
                const Cmd c = p.next();
                if (c == Cmd::Done) break;
                switch (c) {
                case Cmd::JoinLoad:
                    if (!was_in_flight || !prefetch_done) { std::cerr << "  [fuzz] JoinLoad with no finished flight\n"; ++violations; }
                    joined = true;
                    prev_was_applied_swap = false;
                    break;
                case Cmd::ApplySwap: {
                    // deferred (phase B) swap must follow the join of ITS flight
                    if (was_in_flight && !joined) { std::cerr << "  [fuzz] deferred ApplySwap before JoinLoad\n"; ++violations; }
                    const bool applied = rnd(4) != 0;   // 25% capacity-reject
                    p.on_swap_result(applied);
                    prev_was_applied_swap = applied;
                    break;
                }
                case Cmd::NotifySwapApplied:
                    if (!prev_was_applied_swap) { std::cerr << "  [fuzz] Notify without an applied swap\n"; ++violations; }
                    prev_was_applied_swap = false;
                    break;
                case Cmd::ComputeDeltas: {
                    if (p.in_flight()) { std::cerr << "  [fuzz] ComputeDeltas while in flight\n"; ++violations; }
                    RebuildProtocol::DeltasReport r;
                    r.has_changes = rnd(4) != 0;
                    r.all_resident = rnd(2) == 0;
                    r.storage_changed = rnd(2) == 0;
                    p.on_deltas(r);
                    break;
                }
                case Cmd::StartStorageUpdate:
                    if (storage_started_this_iter) { std::cerr << "  [fuzz] second StartStorageUpdate in one iteration\n"; ++violations; }
                    // single-flight: the protocol may not start a NEW load while one runs
                    if (was_in_flight && !joined) { std::cerr << "  [fuzz] StartStorageUpdate over a live flight\n"; ++violations; }
                    storage_started_this_iter = true;
                    break;
                default: break;
                }
                // Notify-after-storage contract is checked structurally by the
                // directed scenarios; here we only need "notify => applied swap".
            }
        }
        if (violations == 0) std::cout << "  fuzz 20000 iterations: invariants hold" << std::endl;
        else ok = false;
    }

    harness::summary();
    std::cout << (ok ? "REBUILDPROTO RESULT: PASS" : "REBUILDPROTO RESULT: FAIL") << std::endl;
    return ok;
}
