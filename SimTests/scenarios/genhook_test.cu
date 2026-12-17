#include "scenarios/genhook_test.h"
#include "harness.h"

#include <iostream>
#include <vector>
#include <memory>
#include <chrono>
#include <thread>
#include <filesystem>
#include <cuda_runtime.h>
// Standalone library surface for the genhook smoke (no SimAPI involved).
#include "infinite_gpu_world.h"

namespace genhook_test {

    struct Content {
        int magic;
        int px;
        int py;
        int generation;
    };

    static constexpr int STAMP_MAGIC = 0x51F0CAFE;

    __global__ void stampKernel(void* const* slots, const int2* positions, int count, int generation) {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= count) return;
        Content* c = static_cast<Content*>(slots[i]);
        c->magic = STAMP_MAGIC;
        c->px = positions[i].x;
        c->py = positions[i].y;
        c->generation = generation;
    }

    class Provider : public igw::storage::DomainContentProvider {
    public:
        void free() override {
            if (d_slots)     { cudaFree(d_slots);     d_slots = nullptr; }
            if (d_positions) { cudaFree(d_positions); d_positions = nullptr; }
        }

        void prepare_template(void* /*d_back*/, void* d_front, size_t /*block*/) override {
            // Distinct template marker: a domain that missed the hook stays visible.
            Content c{}; c.magic = 0x7E4B1A7E;
            cudaMemcpy(d_front, &c, sizeof(Content), cudaMemcpyHostToDevice);
            cudaMalloc(reinterpret_cast<void**>(&d_slots), CAP * sizeof(void*));
            cudaMalloc(reinterpret_cast<void**>(&d_positions), CAP * sizeof(int2));
        }

        // LOAD THREAD. slots/positions are host arrays valid for this call.
        void generate_domains(const igw::storage::DomainSlot* slots, const int2* positions,
                              int count, cudaStream_t stream) override {
            if (count > CAP) count = CAP;   // test staging bound
            std::vector<void*> fronts(static_cast<size_t>(count));
            for (int i = 0; i < count; ++i) fronts[i] = slots[i].d_front;
            // Synchronous H2D staging (test-grade); the kernel rides the load
            // stream, AFTER the template broadcast (stream FIFO).
            cudaMemcpy(d_slots, fronts.data(), count * sizeof(void*), cudaMemcpyHostToDevice);
            cudaMemcpy(d_positions, positions, count * sizeof(int2), cudaMemcpyHostToDevice);
            constexpr int BS = 128;
            ++m_generation;
            stampKernel<<<(count + BS - 1) / BS, BS, 0, stream>>>(d_slots, d_positions, count, m_generation);
        }

    private:
        static constexpr int CAP = 4096;
        void** d_slots = nullptr;
        int2*  d_positions = nullptr;
        int    m_generation = 0;
    };
}

bool RunGenHookSmoke() {
    std::cout << "\n=== GenHook Smoke (InfiniteGpuWorld standalone) ===" << std::endl;
    using namespace genhook_test;

    cudaStream_t stream = nullptr;
    cudaStreamCreate(&stream);
    bool ok = true;
    {
        igw::Config cfg;
        cfg.compute_stream = stream;
        cfg.prefetch_margin = 1;
        cfg.cache_dir = std::filesystem::current_path() / harness::out_path("cache_genhook");
        igw::InfiniteGpuWorld world(std::move(cfg));

        igw::WorldDesc desc;
        desc.provider = std::make_unique<Provider>();
        desc.content_block_size = sizeof(Content);
        desc.aux_block_size = 0;
        desc.two_layers = false;
        desc.active_capacity = 1024;
        world.add_world(std::move(desc));

        // Drive the rebuild machine until the given target's swap applies.
        auto drive_until_applied = [&](const igw::GridRect& rect) -> bool {
            const uint64_t ticket = world.request_target(rect, 0);
            for (int i = 0; i < 5000; ++i) {
                if (world.poll_and_apply() == ticket) return true;
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            return false;
        };
        // Let a residual prefetch flight finish (poll to Idle).
        auto drain = [&]() {
            for (int i = 0; i < 2000 && world.rebuild_in_flight(); ++i) {
                world.poll_and_apply();
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            cudaDeviceSynchronize();
        };

        auto read_domain = [&](int2 pos, Content& out) -> bool {
            const int idx = world.domain_index(pos, 0);
            if (idx < 0) { std::cerr << "  domain (" << pos.x << "," << pos.y << ") not active\n"; return false; }
            const igw::RawActiveView v = world.view();
            void* slot = nullptr;
            cudaMemcpy(&slot, v.front_slots + idx, sizeof(void*), cudaMemcpyDeviceToHost);
            if (slot == nullptr) { std::cerr << "  null slot for (" << pos.x << "," << pos.y << ")\n"; return false; }
            cudaMemcpy(&out, slot, sizeof(Content), cudaMemcpyDeviceToHost);
            return true;
        };

        // -- Rect A (4x4 at origin): first creation -> hook must stamp positions.
        const igw::GridRect rectA(make_int2(0, 0), make_int2(3, 3));
        if (!drive_until_applied(rectA)) { std::cerr << "  A: swap never applied\n"; ok = false; }
        drain();

        if (ok && world.active_count() != 16) {
            std::cerr << "  active_count=" << world.active_count() << ", expected 16\n"; ok = false;
        }

        int gen00 = -1;
        for (int y = 0; y < 4 && ok; ++y) {
            for (int x = 0; x < 4 && ok; ++x) {
                Content c{};
                if (!read_domain(make_int2(x, y), c)) { ok = false; break; }
                if (c.magic != STAMP_MAGIC || c.px != x || c.py != y) {
                    std::cerr << "  (" << x << "," << y << "): magic=0x" << std::hex << c.magic << std::dec
                              << " px=" << c.px << " py=" << c.py << " — stamp wrong\n";
                    ok = false; break;
                }
                if (x == 0 && y == 0) gen00 = c.generation;
            }
        }
        if (ok) std::cout << "  4x4 stamp pattern OK (gen(0,0)=" << gen00 << ")" << std::endl;

        // -- Fly far away (rect A pages leave the prefetch ring -> evicted to the
        //    cache), then return: content must be RESTORED, not re-generated.
        const igw::GridRect rectB(make_int2(100, 100), make_int2(103, 103));
        if (ok && !drive_until_applied(rectB)) { std::cerr << "  B: swap never applied\n"; ok = false; }
        drain();
        if (ok && !drive_until_applied(rectA)) { std::cerr << "  A(return): swap never applied\n"; ok = false; }
        drain();

        if (ok) {
            Content c{};
            if (!read_domain(make_int2(0, 0), c)) ok = false;
            else if (c.magic != STAMP_MAGIC || c.px != 0 || c.py != 0) {
                std::cerr << "  (0,0) after return: stamp wrong\n"; ok = false;
            }
            else if (c.generation != gen00) {
                std::cerr << "  (0,0) was RE-GENERATED on return (gen " << c.generation
                          << " != " << gen00 << ") — cache restore failed\n";
                ok = false;
            }
            else {
                std::cout << "  return to A: content restored, generation preserved" << std::endl;
            }
        }

        std::cout << (ok ? "GENHOOK RESULT: PASS" : "GENHOOK RESULT: FAIL") << std::endl;
    }
    cudaStreamDestroy(stream);
    return ok;
}
