#!/usr/bin/env python3
"""CAD2BIM v3：从渲染 artists 提取全部几何 → 按平面区域筛选 → 4 层生成 IFC
用法: python3 bim_v3.py in.dxf out.ifc x0 x1 y0 y1（区域为平面坐标范围，毫米）
"""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, ezdxf
from ezdxf.addons.drawing import RenderContext, Frontend
from ezdxf.addons.drawing.matplotlib import MatplotlibBackend

def extract(dxf_path):
    doc = ezdxf.readfile(dxf_path)
    fig = plt.figure(); ax = fig.add_axes([0, 0, 1, 1])
    try:
        Frontend(RenderContext(doc), MatplotlibBackend(ax)).draw_layout(doc.modelspace(), finalize=False)
        segs = _segments(ax)
    finally:
        plt.close(fig)
    return np.array(segs) if segs else np.zeros((0, 4))

def _segments(ax):
    segs = []
    for ln in ax.lines:
        xd, yd = ln.get_xdata(), ln.get_ydata()
        for i in range(len(xd) - 1):
            segs.append((xd[i], yd[i], xd[i+1], yd[i+1]))
    for col in ax.collections:
        try:
            for pth in col.get_paths():
                v = pth.vertices
                codes = pth.codes
                for i in range(len(v) - 1):
                    # MOVETO(1) 是新子路径起点，不能与上一点连成线段
                    if codes is not None and codes[i+1] == 1:
                        continue
                    segs.append((v[i][0], v[i][1], v[i+1][0], v[i+1][1]))
        except Exception:
            pass
    return segs

def origin_of(b):
    """区域左下原点：两个端点都参与取最小（只取起点会让反向线段坐标为负）。"""
    return min(b[:, 0].min(), b[:, 2].min()), min(b[:, 1].min(), b[:, 3].min())

def main():
    if len(sys.argv) != 7:
        print('用法: python3 bim_v3.py in.dxf out.ifc x0 x1 y0 y1'); sys.exit(2)
    src, out = sys.argv[1], sys.argv[2]
    x0, x1 = float(sys.argv[3]), float(sys.argv[4])
    y0, y1 = float(sys.argv[5]), float(sys.argv[6])
    a = extract(src)
    print('  总线段 %d' % len(a))
    mx = (a[:, 0] + a[:, 2]) / 2; my = (a[:, 1] + a[:, 3]) / 2
    keep = (mx >= x0) & (mx <= x1) & (my >= y0) & (my <= y1)
    b = a[keep]
    print('  平面区内 %d' % len(b))
    if len(b) == 0:
        print('  ❌ 空'); sys.exit(1)
    ox, oy = origin_of(b)
    print('  原点(区左下) = (%.0f, %.0f)' % (ox, oy))
    STOREYS = [0.0, 3900.0, 7200.0, 10500.0]
    elems = []
    for k, z in enumerate(STOREYS):
        for xa, ya, xb, yb in b:
            elems.append({'type': 'wall',
                          'p1': [xa - ox, ya - oy], 'p2': [xb - ox, yb - oy],
                          'h': 2800.0, 't': 200.0, 'z': z})
    from ifc_writer import build
    if len(elems) > 6000:
        print('  ⚠️ 构件 %d 超上限 6000，截断（靠后楼层会被截掉）' % len(elems))
    spec = {'storey_h': 3900.0, 'elements': elems[:6000]}
    open(out, 'w', encoding='utf-8').write(build(spec))
    print('  ✅ %s（%d 构件）' % (out, len(spec['elements'])))

if __name__ == '__main__':
    main()
