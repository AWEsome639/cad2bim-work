#!/usr/bin/env python3
"""CAD2BIM v6：按 DXF 图层语义建构件（比按几何猜准得多）。
图层映射：COLS/柱→柱｜WALL/墙→墙｜梁/BEAM→梁｜门窗/DOOR/WINDOW→门窗洞｜其它→忽略
用法: python3 dxf2ifc_layer.py arch.dxf [struct.dxf] out.ifc [--origin X Y] [--unit 1.0]
注：坐标默认毫米，与 ifc_writer 的 IFC 单位声明（MILLI/METRE）一致；
--unit 只缩放坐标数值（如 0.001 转米），IFC 单位声明不变，评分前先确认口径。
门窗图层目前只计数不建模（ifc_writer 暂不支持 opening），运行时会打印跳过数。
尺寸阈值（柱 50–1500、墙 >200、梁 >300）按 DXF 原始坐标判定，假定原始单位毫米；
斜墙/斜梁按包围盒近似为水平/竖直构件。
"""
import sys, math, os, argparse
import ezdxf
from ifc_writer import build

def polys_of(ent):
    t = ent.dxftype()
    if t == 'LINE':
        s, d = ent.dxf.start, ent.dxf.end
        return [[(float(s.x), float(s.y)), (float(d.x), float(d.y))]]
    if t == 'LWPOLYLINE':
        pts = [(float(p[0]), float(p[1])) for p in ent.get_points()]
        if len(pts) >= 2:
            if ent.closed and pts[0] != pts[-1]:
                pts = pts + [pts[0]]  # 闭合标志不重复首点，补上供闭合判定
            return [pts]
    if t == 'POLYLINE':
        pts = [(float(v.dxf.location.x), float(v.dxf.location.y)) for v in ent.vertices]
        if len(pts) >= 2:
            if ent.is_closed and pts[0] != pts[-1]:
                pts = pts + [pts[0]]
            return [pts]
    if t in ('CIRCLE', 'ARC'):
        c = ent.dxf.center; r = float(ent.dxf.radius)
        n = 24
        import math as m
        return [[(c.x + r*m.cos(2*m.pi*i/n), c.y + r*m.sin(2*m.pi*i/n)) for i in range(n)]]
    return []

def collect(path):
    doc = ezdxf.readfile(path)
    buckets = {}
    for e in doc.modelspace():
        lay = (e.dxf.layer or '').upper()
        polys = polys_of(e)
        if not polys: continue
        if 'COLS' in lay or '柱' in lay: key = 'column'
        elif 'WALL' in lay or '墙' in lay: key = 'wall'
        elif '梁' in lay or 'BEAM' in lay: key = 'beam'
        elif '门窗' in lay or 'DOOR' in lay or 'WINDOW' in lay: key = 'opening'
        else: continue
        buckets.setdefault(key, []).extend(polys)
    return buckets

def clip_limit(unit, has_origin):
    """裁剪半径（缩放后坐标单位）。CLIP_M/默认 30 均以米计；
    坐标经 unit 缩放（原始毫米 × unit），故换算为 30m = 30000×unit。
    未给原点时默认不裁剪（DXF 坐标常在数十万毫米量级）。"""
    default_m = 30.0 if has_origin else 1e7
    return float(os.environ.get('CLIP_M', default_m)) * 1000.0 * unit

def bbox(poly):
    xs = [p[0] for p in poly]; ys = [p[1] for p in poly]
    return min(xs), min(ys), max(xs), max(ys)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('arch'); ap.add_argument('struct', nargs='?'); ap.add_argument('out', nargs='?')
    ap.add_argument('--origin', nargs=2, type=float, default=[0.0, 0.0])
    ap.add_argument('--unit', type=float, default=1.0)
    ap.add_argument('--storey', type=float, default=3000.0)
    a = ap.parse_args()
    if a.out is None:  # 只给 arch + out 时，struct 位置参数实际是输出路径
        if a.struct is None:
            ap.error('需要 out.ifc')
        a.out, a.struct = a.struct, None
    ox, oy = a.origin; u = a.unit
    tr = lambda p: ((p[0]-ox)*u, (p[1]-oy)*u)
    elems = []
    for path in [x for x in (a.arch, a.struct) if x]:
        try: b = collect(path)
        except Exception as e:
            print('  跳过', path, e); continue
        if b.get('opening'):
            print(f"  门窗洞 {len(b['opening'])} 个未建模（ifc_writer 暂不支持 opening，已跳过）")
        for key, polys in b.items():
            for poly in polys:
                if len(poly) < 2: continue
                x0, y0, x1, y1 = bbox(poly)
                w, h = x1-x0, y1-y0
                if key == 'column' and 50 < w < 1500 and 50 < h < 1500:
                    cx, cy = tr(((x0+x1)/2, (y0+y1)/2))
                    elems.append({'type':'column','xy':[cx,cy],'w':max(w*u,0.2),'d':max(h*u,0.2),'h':a.storey*u})
                elif key == 'wall' and max(w, h) > 200:
                    # 双线墙：单条线时厚度取标准 200mm；闭合矩形时取短边
                    closed = len(poly) >= 3 and abs(poly[0][0]-poly[-1][0]) < 1 and abs(poly[0][1]-poly[-1][1]) < 1
                    t_mm = min(w, h) if (closed and min(w, h) > 100) else 200.0
                    if w >= h:
                        elems.append({'type':'wall','p1':list(tr((x0,(y0+y1)/2))),'p2':list(tr((x1,(y0+y1)/2))),'h':2800*u,'t':t_mm*u})
                    else:
                        elems.append({'type':'wall','p1':list(tr(((x0+x1)/2,y0))),'p2':list(tr(((x0+x1)/2,y1))),'h':2800*u,'t':t_mm*u})
                elif key == 'beam' and max(w, h) > 300:
                    if w >= h:
                        elems.append({'type':'beam','p1':list(tr((x0,(y0+y1)/2))),'p2':list(tr((x1,(y0+y1)/2))),'z':(a.storey-500)*u,'w':300*u,'h':500*u})
                    else:
                        elems.append({'type':'beam','p1':list(tr(((x0+x1)/2,y0))),'p2':list(tr(((x0+x1)/2,y1))),'z':(a.storey-500)*u,'w':300*u,'h':500*u})
    # 裁剪到建筑范围（默认 ±30 m），去掉图例/远处的杂线
    # 未给原点时不要裁剪（DXF 坐标常在数十万毫米量级）；给了原点才用 30 m
    lim = clip_limit(u, bool(ox or oy))
    # 用"墙"的坐标中位数定位主图，避免各图分散导致误裁
    wx=[]; wy=[]; mx=my=0.0
    if elems:
        import statistics as _st
        wx = [e['p1'][0] for e in elems if e['type']=='wall'] + [e['p2'][0] for e in elems if e['type']=='wall']
        wy = [e['p1'][1] for e in elems if e['type']=='wall'] + [e['p2'][1] for e in elems if e['type']=='wall']
        if wx and wy:
            mx, my = _st.median(wx), _st.median(wy)
            print(f"  主图中心 ≈ ({mx:.1f},{my:.1f}) m")
    def inside(e):
        pts = []
        if 'p1' in e: pts = [e['p1'], e['p2']]
        elif 'xy' in e: pts = [e['xy']]
        else: pts = [[c for c in e.get('poly', [[0,0]])[0]]]
        for p in pts:
            # 以墙坐标中位数为中心裁剪（无墙时 mx=my=0，退化为原点中心）
            if abs(p[0]-mx) > lim or abs(p[1]-my) > lim: return False
        return True
    before = len(elems)
    elems = [e for e in elems if inside(e)]
    print(f"  裁剪 {before} → {len(elems)}（半径 {lim:g}，缩放后坐标单位）")
    if not elems:
        print('  ❌ 无构件，不写出'); sys.exit(1)
    if len(elems) > 1500:
        print(f"  ⚠️ 构件 {len(elems)} 超上限 1500，截断")
    spec = {'storey_h': a.storey*u, 'elements': elems[:1500]}
    open(a.out,'w',encoding='utf-8').write(build(spec))
    from collections import Counter
    c = Counter(e['type'] for e in spec['elements'])
    print(f"  {a.out}: {dict(c)}｜总 {len(spec['elements'])}")

if __name__ == '__main__':
    main()
