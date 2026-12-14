#!/usr/bin/env python3
"""v12：渲染提取几何（可靠）+ 按线段长度/角度启发式分类（无图层时）"""
import sys, numpy as np
import bim_v3 as B
def cls(xa,ya,xb,yb):
    L=np.hypot(xb-xa, yb-ya)
    ang=np.degrees(np.arctan2(yb-ya, xb-xa))%180
    # 长直 → 梁/轴线；很短 → 钢筋/标注；中等 → 墙
    if L>3000: return "beam"
    if L<400: return 'slab'
    return 'wall'
def main():
    src,out=sys.argv[1],sys.argv[2]
    x0,x1,y0,y1=[float(v) for v in sys.argv[3:7]]
    a=B.extract(src)
    mx=(a[:,0]+a[:,2])/2; my=(a[:,1]+a[:,3])/2
    b=a[(mx>=x0)&(mx<=x1)&(my>=y0)&(my<=y1)]
    print('  区域线段 %d' % len(b))
    if not len(b): print('  ❌ 空'); return
    ox,oy=b[:,0].min(),b[:,1].min()
    STOREYS=[0.0,3900.0,7200.0,10500.0]
    elems=[]
    from collections import Counter
    cnt=Counter()
    for z in STOREYS:
        for xa,ya,xb,yb in b:
            c=cls(xa,ya,xb,yb); cnt[c]+=1
            p1=[xa-ox,ya-oy]; p2=[xb-ox,yb-oy]
            if c=='slab':
                cx=(p1[0]+p2[0])/2; cy=(p1[1]+p2[1])/2
                elems.append({'type':'column','xy':[cx,cy],'w':300.0,'d':300.0,'h':3900.0,'z':z})
            else:
                elems.append({'type':c,'p1':p1,'p2':p2,'h':2800.0,'t':200.0,'z':z})
    from dxf2ifc_layer import build
    spec={'storey_h':3900.0,'elements':elems[:8000]}
    open(out,'w',encoding='utf-8').write(build(spec))
    print('  分类:', dict(cnt))
    print('  ✅ %s（%d 构件）'%(out,len(spec['elements'])))
if __name__=='__main__': main()
