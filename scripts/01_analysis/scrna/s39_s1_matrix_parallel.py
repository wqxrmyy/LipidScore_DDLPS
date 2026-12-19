# -*- coding: utf-8 -*-
"""
#39 Step 1: Raw counts matrix (550,902,472 B) is downloaded in parallel in chunks
Reason: The overall GET for a single connection will be dragged to ~10 KB/s and silently truncated; the measured Range fetch can reach ~580 KB/s.
Strategy: 4 MB blocks + independent Range for each block + multi-threading + block-by-block implementation (breakpoints can be resumed) → sequential merging → gzip full verification → dimension assertion → SHA256
Output: _work/s39_s1_matrix_report.json / .txt; log _work/s39_s1_dl.log
"""
import os, io, json, gzip, time, hashlib, urllib.request, threading, datetime
from concurrent.futures import ThreadPoolExecutor, as_completed

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
G = os.path.join(W, "gse221493")
CH = os.path.join(G, "_chunks")
os.makedirs(CH, exist_ok=True)
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221493/suppl/"
FN = "GSE221493_sc_LPS_atlas_raw_counts_matrix.mtx.gz"
URL = BASE + FN
DST = os.path.join(G, FN)
UA = {"User-Agent": "Mozilla/5.0 (compatible; academic-research)"}
TODAY = datetime.date.today().isoformat()

CHUNK = 4 << 20          # 4 MB
WORKERS = 4
TRIES = 12
TIMEOUT = 100

TOTAL = 550902472

_log_lock = threading.Lock()
lf = io.open(os.path.join(W, "s39_s1_dl.log"), "w", encoding="utf-8")
def L(s):
    with _log_lock:
        lf.write("%s %s\n" % (time.strftime("%H:%M:%S"), s)); lf.flush()

def head_size(url, tries=6):
    for k in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers=UA, method="HEAD")
            with urllib.request.urlopen(req, timeout=60) as r:
                cl = r.headers.get("Content-Length")
                if cl:
                    return int(cl)
        except Exception as e:
            L("HEAD retry %d: %s" % (k, str(e)[:60]))
        time.sleep(1 + k)
    return None

def fetch_window(idx):
    """Download the idx block; return (idx, status string, time taken)"""
    start = idx * CHUNK
    end = min(start + CHUNK, TOTAL) - 1
    want = end - start + 1
    dst = os.path.join(CH, "c%05d.bin" % idx)
    if os.path.exists(dst) and os.path.getsize(dst) == want:
        return idx, "cached", 0.0
    t0 = time.time()
    for k in range(1, TRIES + 1):
        h = dict(UA); h["Range"] = "bytes=%d-%d" % (start, end)
        try:
            req = urllib.request.Request(URL, headers=h)
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                if getattr(r, "status", 200) != 206:
                    raise ValueError("status %s != 206" % getattr(r, "status", "?"))
                buf = bytearray()
                while len(buf) < want:
                    c = r.read(min(1 << 16, want - len(buf)))
                    if not c:
                        break
                    buf += c
            if len(buf) != want:
                raise ValueError("Window length %d != %d" % (len(buf), want))
            with open(dst + ".t", "wb") as f:
                f.write(buf)
            os.replace(dst + ".t", dst)
            return idx, "ok(try%d)" % k, time.time() - t0
        except Exception as e:
            L("  chunk %d retry %d/%d: %s: %s" % (idx, k, TRIES, type(e).__name__, str(e)[:60]))
            time.sleep(min(1 + k, 10))
    return idx, "FAIL", time.time() - t0

def main():
    L("=" * 70)
    L("Chunked parallel download of raw counts matrix [%s]" % TODAY)
    L("=" * 70)
    exp = head_size(URL)
    L("HEAD Content-Length = %s" % exp)
    global TOTAL
    if exp:
        TOTAL = exp
    nchunk = (TOTAL + CHUNK - 1) // CHUNK
    L("Number of chunks = %d (%d B per chunk, %d threads)" % (nchunk, CHUNK, WORKERS))
    L("")

    done = 0
    t_start = time.time()
    fails = []
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(fetch_window, i): i for i in range(nchunk)}
        for fu in as_completed(futs):
            idx, st, dt = fu.result()
            done += 1
            if st == "FAIL":
                fails.append(idx)
                L("[%3d/%3d] chunk %d %s" % (done, nchunk, idx, st))
            elif st == "cached":
                pass
            else:
                el = time.time() - t_start
                rate = (done * CHUNK / 1048576.0) / max(el, 1e-9)
                L("[%3d/%3d] chunk %d %s %.1fs | total %.1f MB | %.0f KB/s"
                  % (done, nchunk, idx, st, dt, done * CHUNK / 1048576.0, rate * 1024))

    L("")
    L("Chunking completed: %d chunks, failed %d chunks %s" % (nchunk, len(fails), fails[:20]))
    if fails:
        L("!! There is a failed block and it is not merged. You can rerun this script to continue the download.")
        return 1

    # ---- Merge
    L("Merge in order -> %s" % DST)
    tmp = DST + ".part"
    with open(tmp, "wb") as out:
        for i in range(nchunk):
            p = os.path.join(CH, "c%05d.bin" % i)
            with open(p, "rb") as f:
                while True:
                    b = f.read(1 << 22)
                    if not b:
                        break
                    out.write(b)
    if os.path.getsize(tmp) != TOTAL:
        L("!! Length after merging %d != %d" % (os.path.getsize(tmp), TOTAL))
        return 1
    os.replace(tmp, DST)
    L("Merge completed %d B (%.1f MB)" % (TOTAL, TOTAL / 1048576.0))

    # ---- Verification
    L("")
    L("=" * 70); L("check"); L("=" * 70)
    L("① Full gzip decompression…")
    t0 = time.time(); nbytes = 0; ok = True; info = ""
    try:
        with gzip.open(DST, "rb") as g:
            while True:
                b = g.read(1 << 24)
                if not b:
                    break
                nbytes += len(b)
    except Exception as e:
        ok = False; info = "%s: %s" % (type(e).__name__, str(e))
    L("Unzip %s: %s (%.1fs)" % ("success" if ok else "fail",
                                  ("%d B" % nbytes) if ok else info, time.time() - t0))

    dims = None
    if ok:
        with gzip.open(DST, "rt", encoding="utf-8", errors="replace") as g:
            hdr = [g.readline().rstrip("\n") for _ in range(6)]
        L("② MatrixMarket header:")
        for i, h in enumerate(hdr[:4]):
            L("   L%d: %s" % (i + 1, h[:110]))
        for h in hdr:
            if h and not h.startswith("%"):
                p = h.split()
                if len(p) >= 3:
                    dims = tuple(int(x) for x in p[:3])
                break
        L("③ Dimension = %s" % (dims,))
        L("Assert features(line)==49632: %s" % ("OK" if dims and dims[0] == 49632 else "FAIL"))
        L("Assert cells(column)==102753: %s" % ("OK" if dims and dims[1] == 102753 else "FAIL"))

    L("④ SHA256…")
    t0 = time.time()
    h = hashlib.sha256()
    with open(DST, "rb") as f:
        while True:
            b = f.read(1 << 22)
            if not b:
                break
            h.update(b)
    sha = h.hexdigest()
    L("   sha256 = %s  (%.1fs)" % (sha, time.time() - t0))

    rep = {"date": TODAY, "file": FN, "bytes": os.path.getsize(DST),
           "head_content_length": TOTAL, "decompressed_bytes": nbytes if ok else None,
           "gzip_ok": ok, "dims": dims, "sha256": sha,
           "assert_features_49632": bool(dims and dims[0] == 49632),
           "assert_cells_102753": bool(dims and dims[1] == 102753),
           "chunks": nchunk, "chunk_bytes": CHUNK, "workers": WORKERS,
           "elapsed_sec": round(time.time() - t_start, 1)}
    with io.open(os.path.join(W, "s39_s1_matrix_report.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=2)
    with io.open(os.path.join(W, "s39_s1_matrix_report.txt"), "w", encoding="utf-8") as f:
        f.write(open(os.path.join(W, "s39_s1_dl.log"), encoding="utf-8").read())
    L("")
    L("STEP1-MATRIX DONE  gzip_ok=%s dims=%s" % (ok, dims))
    return 0

rc = main()
lf.close()
print("rc =", rc)
