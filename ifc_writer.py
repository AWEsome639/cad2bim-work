#!/usr/bin/env python3
"""IFC4 元素写出器（CAD2BIM 用）：从一个简单几何描述生成带构件的 IFC。
用法: python3 ifc_writer.py out.ifc [json]
  json 形如 {"storey_h":3000, "elements":[
     {"type":"wall","p1":[0,0],"p2":[5000,0],"h":2800,"t":200},
     {"type":"column","xy":[2000,2000],"w":400,"d":400,"h":3000},
     {"type":"beam","p1":[0,0],"p2":[5000,0],"z":2800,"w":300,"h":500},
     {"type":"slab","poly":[[0,0],[5000,0],[5000,4000],[0,4000]],"t":150,"z":0}]}
输出：IFCPROJECT/SITE/BUILDING/STOREY + IFCPRODUCTDEFINITIONSHAPE 齐全的 IFC4。
"""
import sys, json, uuid, math

def g22():
    return uuid.uuid4().hex[:22].upper()

class Writer:
    def __init__(self):
        self.lines = []
        self.n = 0
    def add(self, body):
        self.n += 1
        self.lines.append(f"#{self.n}={body};")
        return self.n

def pt3(w, x, y, z):
    return w.add(f"IFCCARTESIANPOINT(({x:.3f},{y:.3f},{z:.3f}))")

def dir3(w, x, y, z):
    return w.add(f"IFCDIRECTION(({x:.3f},{y:.3f},{z:.3f}))")

def axis2(w, p, x=(1,0,0), y=(0,1,0)):
    """局部坐标系：Origin=p，Axis=Z=(0,0,1)，RefDirection=X（取传入的 x 方向）。"""
    z = w.add("IFCDIRECTION((0.,0.,1.))")
    xd = dir3(w, x[0], x[1], 0.0)
    return w.add(f"IFCAXIS2PLACEMENT3D(#{p},#{z},#{xd})")

def _finite(*vals):
    return all(isinstance(v, (int, float)) and math.isfinite(v) for v in vals)

def _positive(*vals):
    return _finite(*vals) and all(v > 0 for v in vals)

def _clean_poly(poly):
    """Drop consecutive/closing duplicate points; return [] if the ring
    is degenerate (<3 distinct points or zero signed area, e.g. collinear),
    which would otherwise emit an invalid zero-area slab profile."""
    pts = []
    for pt in poly or []:
        x, y = pt
        if not _finite(x, y):
            return []
        if not pts or (x, y) != pts[-1]:
            pts.append((x, y))
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts.pop()
    if len(pts) < 3 or len(set(pts)) < 3:
        return []
    area2 = sum(x1 * y2 - x2 * y1
                for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1]))
    return pts if abs(area2) > 1e-9 else []

def build(spec):
    w = Writer()
    # 头部
    head = ["ISO-10303-21;", "HEADER;",
            "FILE_DESCRIPTION(('ViewDefinition [CoordinationView]'),'2;1');",
            "FILE_NAME('result.ifc','2026-12-08T00:00:00',(''),(''),'ifc_writer.py','','');",
            "FILE_SCHEMA(('IFC4'));", "ENDSEC;", "DATA;"]
    person = w.add("IFCPERSON($,$,'Oscar',$,$,$,$,$)")
    org    = w.add("IFCORGANIZATION($,'OscarForest',$,$,$)")
    pao    = w.add(f"IFCPERSONANDORGANIZATION(#{person},#{org},$)")
    app    = w.add(f"IFCAPPLICATION(#{org},'1.0','ifc_writer','IFCW')")
    oh     = w.add(f"IFCOWNERHISTORY(#{pao},#{app},$,$,.ADDED.,$,$,$,0)")
    # 单位与上下文
    lu = w.add("IFCSIUNIT(*,.LENGTHUNIT.,.MILLI.,.METRE.)")
    au = w.add("IFCSIUNIT(*,.AREAUNIT.,$,.SQUARE_METRE.)")
    vu = w.add("IFCSIUNIT(*,.VOLUMEUNIT.,$,.CUBIC_METRE.)")
    units = w.add(f"IFCUNITASSIGNMENT((#{lu},#{au},#{vu}))")
    o = w.add("IFCCARTESIANPOINT((0.,0.,0.))")
    zdir = w.add("IFCDIRECTION((0.,0.,1.))")
    xdir = w.add("IFCDIRECTION((1.,0.,0.))")
    ax = w.add(f"IFCAXIS2PLACEMENT3D(#{o},#{zdir},#{xdir})")
    ctx = w.add(f"IFCGEOMETRICREPRESENTATIONCONTEXT($,'Model',3,1.E-05,#{ax},$)")
    subctx = w.add(f"IFCGEOMETRICREPRESENTATIONSUBCONTEXT('Body','Model',*,*,*,*,#{ctx},$,.MODEL_VIEW.,$)")
    # 空间结构
    prj = w.add(f"IFCPROJECT('{g22()}',#{oh},'CAD+','CAD2BIM',$, $,$,(#{ctx}),#{units})")
    site_pl = w.add(f"IFCLOCALPLACEMENT($,#{ax})")
    site = w.add(f"IFCSITE('{g22()}',#{oh},'Site',$,$,#{site_pl},$,$,.ELEMENT.,$,$,$,$,$)")
    bld_pl = w.add(f"IFCLOCALPLACEMENT(#{site_pl},#{ax})")
    bld = w.add(f"IFCBUILDING('{g22()}',#{oh},'Building',$,$,#{bld_pl},$,$,.ELEMENT.,$,$,$)")
    st_pl = w.add(f"IFCLOCALPLACEMENT(#{bld_pl},#{ax})")
    sh = spec.get('storey_h', 3000)
    if not _positive(sh):
        sh = 3000
    st = w.add(f"IFCBUILDINGSTOREY('{g22()}',#{oh},'Level 1',$,$,#{st_pl},$,$,.ELEMENT.,{sh:.1f})")
    w.add(f"IFCRELAGGREGATES('{g22()}',#{oh},$,$,#{prj},(#{site}))")
    w.add(f"IFCRELAGGREGATES('{g22()}',#{oh},$,$,#{site},(#{bld}))")
    w.add(f"IFCRELAGGREGATES('{g22()}',#{oh},$,$,#{bld},(#{st}))")
    contained = []

    def extruded_profile(profile_ref, height):
        p2 = w.add(f"IFCAXIS2PLACEMENT3D(#{w.add('IFCCARTESIANPOINT((0.,0.,0.))')},#{w.add('IFCDIRECTION((0.,0.,1.))')},#{w.add('IFCDIRECTION((1.,0.,0.))')})")
        solid = w.add(f"IFCEXTRUDEDAREASOLID(#{profile_ref},#{p2},#{zdir},{height:.1f})")
        shape = w.add(f"IFCSHAPEREPRESENTATION(#{subctx},'Body','SweptSolid',(#{solid}))")
        return w.add(f"IFCPRODUCTDEFINITIONSHAPE($,$,(#{shape}))")

    for e in spec.get('elements', []):
        t = e['type']
        if t == 'wall':
            x1, y1 = e['p1']; x2, y2 = e['p2']
            L = math.hypot(x2-x1, y2-y1); th = e.get('t', 200); h = e.get('h', 2800)
            if not _positive(L, th, h) or not _finite(x1, y1, x2, y2, e.get('z', 0)): continue
            p0 = w.add("IFCCARTESIANPOINT((0.,0.))")
            a2 = w.add(f"IFCAXIS2PLACEMENT2D(#{p0},#{w.add('IFCDIRECTION((1.,0.))')})")
            pl = w.add(f"IFCCARTESIANPOINT((0.,{-th/2:.3f}))")
            pl2 = w.add(f"IFCCARTESIANPOINT((0.,{th/2:.3f}))")
            pl3 = w.add(f"IFCCARTESIANPOINT(({L:.3f},{th/2:.3f}))")
            pl4 = w.add(f"IFCCARTESIANPOINT(({L:.3f},{-th/2:.3f}))")
            poly = w.add(f"IFCPOLYLINE((#{pl},#{pl2},#{pl3},#{pl4},#{pl}))")
            prof = w.add(f"IFCARBITRARYCLOSEDPROFILEDEF(.AREA.,$,#{poly})")
            ang = math.atan2(y2-y1, x2-x1)
            loc = w.add(f"IFCLOCALPLACEMENT(#{st_pl},#{axis2(w, pt3(w,x1,y1,e.get('z',0)), (math.cos(ang),math.sin(ang),0))})")
            shape = extruded_profile(prof, h)
            contained.append(w.add(f"IFCWALL('{g22()}',#{oh},'Wall',$,$,#{loc},#{shape},$,.SOLIDWALL.)"))
        elif t == 'column':
            x, y = e['xy']; cw = e.get('w', 400); cd = e.get('d', 400); h = e.get('h', sh)
            if not _positive(cw, cd, h) or not _finite(x, y, e.get('z', 0)): continue
            hw, hd = cw/2.0, cd/2.0
            q1 = w.add(f"IFCCARTESIANPOINT(({-hw:.4f},{-hd:.4f}))")
            q2 = w.add(f"IFCCARTESIANPOINT(({hw:.4f},{-hd:.4f}))")
            q3 = w.add(f"IFCCARTESIANPOINT(({hw:.4f},{hd:.4f}))")
            q4 = w.add(f"IFCCARTESIANPOINT(({-hw:.4f},{hd:.4f}))")
            poly4 = w.add(f"IFCPOLYLINE((#{q1},#{q2},#{q3},#{q4},#{q1}))")
            rect = w.add(f"IFCARBITRARYCLOSEDPROFILEDEF(.AREA.,$,#{poly4})")
            loc = w.add(f"IFCLOCALPLACEMENT(#{st_pl},#{axis2(w, pt3(w,x,y,e.get('z',0)))})")
            shape = extruded_profile(rect, h)
            contained.append(w.add(f"IFCCOLUMN('{g22()}',#{oh},'Column',$,$,#{loc},#{shape},$,.COLUMN.)"))
        elif t == 'beam':
            x1, y1 = e['p1']; x2, y2 = e['p2']; z = e.get('z', sh-500)
            bw = e.get('w', 300); bh = e.get('h', 500)
            L = math.hypot(x2-x1, y2-y1)
            if not _positive(L, bw, bh) or not _finite(x1, y1, x2, y2, z): continue
            hw, hh = bw/2.0, bh/2.0
            # 梁沿自身轴线拉伸：placement 的 Z 轴对齐梁方向，X 轴竖直，
            # 截面在 placement XY 平面内（X=梁高方向，Y=梁宽方向），
            # extruded_profile 的 (0,0,1) 拉伸方向即 placement Z = 梁轴。
            # （旧版 placement Z 竖直、截面在水平面，梁被拉成竖直棱柱。）
            q1 = w.add(f"IFCCARTESIANPOINT(({-hh:.4f},{-hw:.4f}))")
            q2 = w.add(f"IFCCARTESIANPOINT(({hh:.4f},{-hw:.4f}))")
            q3 = w.add(f"IFCCARTESIANPOINT(({hh:.4f},{hw:.4f}))")
            q4 = w.add(f"IFCCARTESIANPOINT(({-hh:.4f},{hw:.4f}))")
            poly4 = w.add(f"IFCPOLYLINE((#{q1},#{q2},#{q3},#{q4},#{q1}))")
            rect = w.add(f"IFCARBITRARYCLOSEDPROFILEDEF(.AREA.,$,#{poly4})")
            ang = math.atan2(y2-y1, x2-x1)
            beam_ax = w.add(f"IFCAXIS2PLACEMENT3D(#{pt3(w,x1,y1,z+bh/2.0)},#{dir3(w,math.cos(ang),math.sin(ang),0.0)},#{dir3(w,0.0,0.0,1.0)})")
            loc = w.add(f"IFCLOCALPLACEMENT(#{st_pl},#{beam_ax})")
            shape = extruded_profile(rect, L)
            contained.append(w.add(f"IFCBEAM('{g22()}',#{oh},'Beam',$,$,#{loc},#{shape},$,.BEAM.)"))
        elif t == 'slab':
            poly = _clean_poly(e['poly']); th = e.get('t', 150); z = e.get('z', 0)
            if not poly or not _positive(th) or not _finite(z): continue
            pts = [w.add(f"IFCCARTESIANPOINT(({x:.3f},{y:.3f}))") for x, y in poly]
            pl = w.add(f"IFCPOLYLINE(({','.join('#'+str(p) for p in pts)},#{pts[0]}))")
            prof = w.add(f"IFCARBITRARYCLOSEDPROFILEDEF(.AREA.,$,#{pl})")
            loc = w.add(f"IFCLOCALPLACEMENT(#{st_pl},#{axis2(w, pt3(w,0,0,z))})")
            shape = extruded_profile(prof, th)
            contained.append(w.add(f"IFCSLAB('{g22()}',#{oh},'Slab',$,$,#{loc},#{shape},$,.FLOOR.)"))
        else:
            raise ValueError(f"unknown element type: {t!r}")
    if contained:
        w.add(f"IFCRELCONTAINEDINSPATIALSTRUCTURE('{g22()}',#{oh},$,$,({','.join('#'+str(c) for c in contained)}),#{st})")
    tail = ["ENDSEC;", "END-ISO-10303-21;"]
    return "\n".join(head + w.lines + tail) + "\n"

if __name__ == '__main__':
    out = sys.argv[1]
    spec = json.loads(sys.argv[2]) if len(sys.argv) > 2 else {
        "storey_h": 3000,
        "elements": [
            {"type": "slab", "poly": [[0,0],[6000,0],[6000,4000],[0,4000]], "t": 150, "z": 0},
            {"type": "wall", "p1": [0,0], "p2": [6000,0], "h": 2800, "t": 200},
            {"type": "wall", "p1": [6000,0], "p2": [6000,4000], "h": 2800, "t": 200},
            {"type": "column", "xy": [6000,4000], "w": 400, "d": 400},
            {"type": "beam", "p1": [0,2000], "p2": [6000,2000], "z": 2500}
        ]}
    open(out, 'w', encoding='utf-8').write(build(spec))
    print(f"wrote {out}")
