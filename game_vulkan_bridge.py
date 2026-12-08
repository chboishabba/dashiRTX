"""Explicit device acceptance of native SLR DGR1 / DGR2 raster fixtures.

No rule, search, attack, or raster geometry in Python. This is transport
glue for the original dashiCORE ResidentStream, pinned to the aligned-admission and queue/fence
quarantine owner. Invoke only under separately admitted device supervision.
"""
import argparse
import json
import struct
import subprocess
import sys
from pathlib import Path

CORE = "b8ac431acfd03acf837a0e6aac3a1da738ba9364"
WORDS = 258
PIXELS = 16384

def read_exact(f, n):
    v = f.read(n)
    if len(v) != n:
        raise ValueError("truncated game raster record")
    return v

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--core", type=Path, required=True)
    p.add_argument("--fixture", type=Path, required=True)
    p.add_argument("--queue-family", type=int, required=True)
    p.add_argument("--queue-policy", choices=("auto","dedicated_compute_required","graphics_compute_required"), required=True)
    p.add_argument("--allocation-cap", type=int, default=8*1024*1024)
    p.add_argument("--fence-ms", type=int, default=5000)
    a = p.parse_args()
    core = a.core.resolve(strict=True)
    head = subprocess.check_output(["git", "-C", str(core), "rev-parse", "HEAD"], text=True).strip()
    if head != CORE or subprocess.check_output(["git", "-C", str(core), "status", "--porcelain", "--untracked-files=no"], text=True).strip():
        raise ValueError("clean pinned dashiCORE owner required")
    sys.path.insert(0, str(core))
    import numpy as np
    from gpu_vulkan_stream import ResidentStream, Port, Stage
    shader_dir = Path(__file__).resolve().parent / "shaders"
    count = 0
    with a.fixture.open("rb") as f, ResidentStream(
        max_allocation_bytes=a.allocation_cap, vendor_id=0x1002,
        shader_dir=shader_dir, queue_policy=a.queue_policy, queue_family_index=a.queue_family,
        fence_timeout_ns=a.fence_ms*1000000
    ) as s:
        magic = f.read(4)
        if magic not in (b"DGR1", b"DGR2"):
            raise ValueError("invalid or empty game raster fixture")
        go = magic == b"DGR2"
        header = read_exact(f, 12 if go else 16)
        if go:
            seq, n = struct.unpack("<QI", header)
            if not 2 <= n <= 19:
                raise ValueError("invalid Go board size")
            words, pixels, shader = 13+4*n*n, 256*n*n, "go_tiles"
        else:
            seq, _ = struct.unpack("<QQ", header)
            n, words, pixels, shader = 8, WORDS, PIXELS, "game_tiles"
        s.buffer("data", (words,), np.uint32)
        s.buffer("pixels", (pixels,), np.uint32)
        full = s.record((Stage(shader, (Port("data","r"),Port("pixels","w")), (pixels//64,1,1)),),
                        uploads=("data",),downloads=("pixels",))
        partial = s.record((Stage(shader, (Port("data","r"),Port("pixels","rw")), (pixels//64,1,1)),),
                           uploads=("data",),downloads=("pixels",))
        while True:
            if go:
                seq, size = struct.unpack("<QI", header)
                if size != n:
                    raise ValueError("board size changed within fixture")
                mask = read_exact(f, 48)
                dirty = int.from_bytes(mask, "little")
                payload = struct.pack("<I", n)+mask+read_exact(f,16*n*n)
            else:
                seq, dirty = struct.unpack("<QQ", header)
                payload = struct.pack("<Q", dirty)+read_exact(f,1024)
            if seq != count or dirty >> (n*n) or (count == 0 and dirty != (1<<(n*n))-1):
                raise ValueError("missing checkpoint or sequence, invalid dirty support")
            data = np.frombuffer(payload,dtype="<u4").astype(np.uint32,copy=False)
            want = np.frombuffer(read_exact(f,pixels*4),dtype="<u4")
            out, receipt = (full if count == 0 else partial).run({"data":data})
            if s.submission_state != "retired" or receipt["fence_waits"] != 1:
                raise RuntimeError("no actual matching fence retirement")
            np.testing.assert_array_equal(out["pixels"], want)
            print(json.dumps({"seq":seq,"dirty_tiles":dirty.bit_count(),"exact_pixels":pixels,
                              "core":CORE,"retirement":s.submission_state,"receipt":receipt}),flush=True)
            count += 1
            nxt = f.read(4)
            if not nxt:
                break
            if nxt != magic:
                raise ValueError("mixed or invalid raster ABI")
            header = read_exact(f,12 if go else 16)
    print(json.dumps({"status":"PASS_"+magic.decode()+"_DEVICE_FIXTURE","frames":count}),flush=True)

if __name__ == "__main__":
    main()
