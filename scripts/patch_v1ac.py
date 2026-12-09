# 用法: python3 patch_v1ac.py
# 给 run_cosmx.R 的版本开关加一个 v1ac 分支（v1 的 AC 换成 Neftel 的 AC，方案第 12 节 12.1）。已加过则不重复。
import re, sys, pathlib
p = pathlib.Path("run_cosmx.R"); s = p.read_text(encoding="utf-8")
if "v1ac" in s:
    print("v1ac already present"); sys.exit(0)
anchor = "  nomura = marker_panels$GBM$nomura,\n"
if anchor not in s:
    print("anchor line not found; nomura branch missing?"); sys.exit(1)
line = ('  v1ac = { source("cosmx_common.R"); make_v1ac(marker_panels$GBM$GBM_RNA_reference_panel_v1, '
        'marker_panels$GBM$gbmap_neftel_reduced) },\n')
s = s.replace(anchor, anchor + line, 1)
p.write_text(s, encoding="utf-8"); print("v1ac branch added")
