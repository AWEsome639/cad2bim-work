#!/usr/bin/env python3
"""v12：渲染提取几何（可靠）+ 按线段长度启发式分类（无图层时）
用法: python3 bim_v12.py in.dxf out.ifc x0 x1 y0 y1（区域为平面坐标范围，毫米）
"""
import sys, numpy as np
import bim_v3 as B
def cls(xa,ya,xb,yb):
    L=np.hypot(xb-xa, yb-ya)
    # 长 → 梁；很短 → 柱（占位）；中等 → 墙。纯长度启发式，无图层时的回退。
    if L>3000: return 'beam'
    if L<400: return 'column'
    return 'wall'
def main():
    if len(sys.argv)!=7:
        print('用法: python3 bim_v12.py in.dxf out.ifc x0 x1 y0 y1'); sys.exit(2)
    src,out=sys.argv[1],sys.argv[2]
    x0,x1,y0,y1=[float(v) for v in sys.argv[3:7]]
    a=B.extract(src)
    mx=(a[:,0]+a[:,2])/2; my=(a[:,1]+a[:,3])/2
    b=a[(mx>=x0)&(mx<=x1)&(my>=y0)&(my<=y1)]
    print('  区域线段 %d' % len(b))
    if not len(b): print('  ❌ 空'); sys.exit(1)
    ox,oy=B.origin_of(b)
    STOREYS=[0.0,3900.0,7200.0,10500.0]
    elems=[]
    from collections import Counter
    cnt=Counter(cls(xa,ya,xb,yb) for xa,ya,xb,yb in b)  # 按单层线段计，不乘楼层数
    for z in STOREYS:
        for xa,ya,xb,yb in b:
            c=cls(xa,ya,xb,yb)
            p1=[xa-ox,ya-oy]; p2=[xb-ox,yb-oy]
            if c=='column':
                cx=(p1[0]+p2[0])/2; cy=(p1[1]+p2[1])/2
                elems.append({'type':'column','xy':[cx,cy],'w':300.0,'d':300.0,'h':3900.0,'z':z})
            elif c=='beam':
                # 梁贴层顶：z 为梁底（层高 3900 - 梁高 500），与 dxf2ifc_layer 一致
                elems.append({'type':'beam','p1':p1,'p2':p2,'w':200.0,'h':500.0,'z':z+3400.0})
            else:
                elems.append({'type':'wall','p1':p1,'p2':p2,'h':2800.0,'t':200.0,'z':z})
    from ifc_writer import build
    if len(elems)>8000:
        print('  ⚠️ 构件 %d 超上限 8000，截断（靠后楼层会被截掉）' % len(elems))
    spec={'storey_h':3900.0,'elements':elems[:8000]}
    open(out,'w',encoding='utf-8').write(build(spec))
    print('  分类:', dict(cnt))
    print('  ✅ %s（%d 构件）'%(out,len(spec['elements'])))
if __name__=='__main__': main()
