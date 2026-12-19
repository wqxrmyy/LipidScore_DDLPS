# -*- coding: utf-8 -*-
"""
#39 Step 1 (first half): Download the raw counts matrix (550.9 MB)
- HEAD takes Content-Length → Range and resumes uploading after breakpoint
- Full gzip decompression check (CRC32 + ISIZE guaranteed by gzip itself)
- MatrixMarket header dimension assertion: rows == 49632 (features) columns == 102753 (cells)
- SHA256 + download date traces
Output: _work/s39_s1_matrix_report.json/.txt
"""
import os, io, json, gzip, time, hashlib, urllib.request, datetime

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
G = os.path.join(W, "gse221493")
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221493/suppl/"
FN = "GSE221493_sc_LPS_atlas_raw_counts_matrix.mtx.gz"
UA = {"User-Agent": "Mozilla/5.0 (compatible; academic-research; contact: local)"}
TODAY = datetime.date.today().isoformat()

out = []
def A(s=""):
    out.append(str(s)); print(s, flush=True)

def flush():
    with io.open(os.path.join(W, "s39_s1_matrix_report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(out))

def head_size(url, tries=6):
    for k in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers=UA, method="HEAD")
            with urllib.request.urlopen(req, timeout=60) as r:
                cl = r.headers.get("Content-Length")
                if cl:
                    return int(cl)
        except Exception as e:
            A("  [head retry %d] %s" % (k, str(e)[:60]))
        time.sleep(1 + k)
    return None

def gz_full_ok(path):
    try:
        n = 0
        with gzip.open(path, "rb") as g:
            while True:
                b = g.read(1 << 24)
                if not b:
                    break
                n += len(b)
        return True, n
    except Exception as e:
        return False, "%s: %s" % (type(e).__name__, str(e))

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 22)
            if not b:
                break
            h.update(b)
    return h.hexdigest()

A("=" * 74)
A("Step 1 First half: raw counts matrix download and verification [%s]" % TODAY)
A("=" * 74)

url = BASE + FN
dst = os.path.join(G, FN)
tmp = dst + ".part"
expect = head_size(url)
A("  HEAD Content-Length = %s B (%.1f MB)" % (expect, expect / 1048576.0))
flush()

# Residual .part processing
if os.path.exists(tmp) and expect is not None:
    sz = os.path.getsize(tmp)
    if sz >= expect:
        A("[part] Residual .part %d B >= Expectation → Claim after verification" % sz)
    else:
        A("[part] Remaining .part %d B → Resume" % sz)

tries = 40
for k in range(1, tries + 1):
    have = os.path.getsize(tmp) if os.path.exists(tmp) else 0
    if expect is not None and have > expect:
        os.remove(tmp); have = 0
    hdr = dict(UA)
    if have:
        hdr["Range"] = "bytes=%d-" % have
    try:
        req = urllib.request.Request(url, headers=hdr)
        with urllib.request.urlopen(req, timeout=300) as r:
            code = getattr(r, "status", 200)
            mode = "ab" if (have and code == 206) else "wb"
            if mode == "wb":
                have = 0
                if expect is None:
                    cl = r.headers.get("Content-Length")
                    if cl:
                        expect = int(cl)
            got = have
            t0 = time.time()
            with open(tmp, mode) as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b); got += len(b)
                    if got % (32 << 20) < (1 << 20):
                        el = time.time() - t0
                        A("      ... %6.1f MB / %5.1f MB  (%.2f MB/s)"
                          % (got / 1048576.0, (expect or 0) / 1048576.0,
                             (got - have) / 1048576.0 / max(el, 0.01)))
                        flush()
        if expect is not None and got != expect:
            raise ValueError("Length does not match %d != %d" % (got, expect))
        os.replace(tmp, dst)
        A("[ok] Download completed %d B (attempted %d times)" % (got, k))
        break
    except Exception as e:
        A("  [retry %d/%d] %s: %s" % (k, tries, type(e).__name__, str(e)[:70]))
        if "416" in str(e) or "Range Not Satisfiable" in str(e):
            if os.path.exists(tmp):
                os.remove(tmp)
            A("→ 416: Discard .part and download it from the beginning")
        time.sleep(min(3 + 3 * k, 30))
    flush()
else:
    A("[FAIL] Retries exhausted")

# ---------------- Verification
if os.path.exists(dst):
    A("")
    A("=" * 74)
    A("check")
    A("=" * 74)
    A("File %s" % dst)
    A("Byte %d (expected %s) %s" % (os.path.getsize(dst), expect,
                                 "✓" if expect == os.path.getsize(dst) else "✗"))

    A("① Full gzip decompression in progress (about 550 MB → several GB)…")
    flush()
    t0 = time.time()
    ok, info = gz_full_ok(dst)
    A("Unzip %s: %s (%.1fs)" % ("success" if ok else "fail",
                                   ("%d B" % info) if ok else info, time.time() - t0))
    if not ok:
        A("!! gzip verification failed, file is not available")
    else:
        # ②MatrixMarket header
        with gzip.open(dst, "rt", encoding="utf-8", errors="replace") as g:
            hdr = []
            for _ in range(6):
                hdr.append(g.readline().rstrip("\n"))
        A("② MatrixMarket header:")
        for i, h in enumerate(hdr[:4]):
            A("      L%d: %s" % (i + 1, h[:100]))
        data_line = None
        for h in hdr:
            if h and not h.startswith("%"):
                data_line = h; break
        dims = None
        if data_line:
            p = data_line.split()
            if len(p) >= 3:
                dims = tuple(int(x) for x in p[:3])
        A("③ Dimension = %s (Matrix Market is genes × cells)" % (dims,))
        A("Assert features(line) == 49632 : %s" % ("✓" if dims and dims[0] == 49632 else "✗"))
        A("Assert cells(column) == 102753: %s" % ("✓" if dims and dims[1] == 102753 else "✗"))

        A("④ SHA256 calculating...")
        flush()
        t0 = time.time()
        h = sha256(dst)
        A("     sha256 = %s" % h)
        A("Time consuming %.1fs" % (time.time() - t0))

        rep = {"date": TODAY, "file": FN, "bytes": os.path.getsize(dst),
               "expected_bytes": expect, "decompressed_bytes": info,
               "dims": dims, "sha256": h,
               "assert_features_49632": bool(dims and dims[0] == 49632),
               "assert_cells_102753": bool(dims and dims[1] == 102753)}
        with io.open(os.path.join(W, "s39_s1_matrix_report.json"), "w", encoding="utf-8") as f:
            json.dump(rep, f, ensure_ascii=False, indent=2)
        A("")
        A("STEP0/1-MATRIX DONE")

flush()
print("written s39_s1_matrix_report.txt")
