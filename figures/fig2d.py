# fig2d.py  version 4.3  (2026-12-13: base rungs solid orange instead of dashed; no other dashed lines, so dashes mean X-edges only)
import json,math
D=json.load(open('ex3.json')); P={k:tuple(v) for k,v in D['P'].items()}
ren={'r':'r','b':'a','a':'b','d':'c','c':'d','j':'e','k':'f','f':'g','g':'h','h':'i','i':'j','e':'k'}
S=31; CX=290; CY=262
pt=lambda v:(CX+P[v][0]*S, CY-P[v][1]*S)
F0='#c4c4c4'; F1='#ececec'; F2='#ececec'; F3='#d6d6d6'
inner=[(('r','a','b'),'1',F0),(('r','b','c'),'1',F0),(('r','c','d'),'1',F0),(('r','d','a'),'1',F0),
 (('e','a','d'),'0',F2),(('e','d','c'),'0',F2),(('e','c','a'),'0',F2),
 (('a','b','h'),'0',F1),(('b','c','j'),'0',F1),(('c','a','f'),'0',F1),
 (('a','f','g'),'1',F1),(('a','g','h'),'1',F1),(('b','h','i'),'1',F1),(('b','i','j'),'1',F1),(('c','j','k'),'1',F1),(('c','k','f'),'1',F1)]
Hx=['f','g','h','i','j','k']
outer=[]
for m in range(6):
    outer.append(((Hx[m],Hx[(m+1)%6],'o%d'%m),'0')); outer.append(((Hx[(m+1)%6],'o%d'%m,'o%d'%((m+1)%6)),'1'))
R=max(math.hypot(*P['o%d'%m]) for m in range(6))*S
Rmin=min(math.hypot(*P['o%d'%m]) for m in range(6))*S
Rh=max(math.hypot(*P[v]) for v in Hx)*S
A0=Rh/R; A1=Rmin/R*0.97
W,H=1100,540
FONT="font-family='Lato, Helvetica, Arial, sans-serif'"
s=[f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>","<rect width='100%' height='100%' fill='white'/>",
"<defs><marker id='ar' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='5' markerHeight='5' orient='auto'><path d='M0 0L10 5L0 10z' fill='#000'/></marker>",
f"<radialGradient id='ff' gradientUnits='userSpaceOnUse' cx='{CX}' cy='{CY}' r='{R}'><stop offset='{A0:.3f}' stop-color='{F3}' stop-opacity='1'/><stop offset='{A1:.3f}' stop-color='{F3}' stop-opacity='0'/></radialGradient>",
f"<radialGradient id='fs' gradientUnits='userSpaceOnUse' cx='{CX}' cy='{CY}' r='{R}'><stop offset='{A0*0.97:.3f}' stop-color='#222' stop-opacity='1'/><stop offset='{A1:.3f}' stop-color='#222' stop-opacity='0'/></radialGradient>",
f"<radialGradient id='ft' gradientUnits='userSpaceOnUse' cx='{CX}' cy='{CY}' r='{R}'><stop offset='0.62' stop-color='#000' stop-opacity='1'/><stop offset='0.97' stop-color='#000' stop-opacity='0.25'/></radialGradient></defs>"]
poly=lambda q,fill,extra='':f"<polygon points='{' '.join(f'{x:.1f},{y:.1f}' for x,y in q)}' fill='{fill}' {extra}/>"
# outer rungs (fanned, fading)
TY=pt('i')[1]; BY=pt('f')[1]; Y0=TY-46; Y1=BY+46
s.append(f"<defs><linearGradient id='vg' gradientUnits='userSpaceOnUse' x1='0' y1='{TY-40}' x2='0' y2='{BY+40}'><stop offset='0' stop-color='#000'/><stop offset='{30/(BY-TY+80):.3f}' stop-color='#fff'/><stop offset='{1-30/(BY-TY+80):.3f}' stop-color='#fff'/><stop offset='1' stop-color='#000'/></linearGradient><mask id='vm' maskUnits='userSpaceOnUse' x='0' y='0' width='{W}' height='{H}'><rect x='0' y='0' width='{W}' height='{H}' fill='url(#vg)'/></mask></defs><g mask='url(#vm)'>")
for m in range(6):
    for v,o in ((Hx[m],'o%d'%m),(Hx[(m+1)%6],'o%d'%m),(Hx[m],'q%d'%m)):
        (x1,y1),(x2,y2)=pt(v),pt(o)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='url(#fs)' stroke-width='1.2'/>")
s.append("</g>")
# first face of T1.1: (h, g, o1) in internal names = (i, h, o1) as drawn
s.append(f"<defs><radialGradient id='fr' gradientUnits='userSpaceOnUse' cx='{CX}' cy='{CY}' r='{R}'><stop offset='{A0:.3f}' stop-color='{F0}' stop-opacity='1'/><stop offset='{A1:.3f}' stop-color='{F0}' stop-opacity='0'/></radialGradient></defs>")
s.append(poly([pt(v) for v in ("h","g","o1")],"url(#fr)",""))
(x1,y1),(x2,y2)=pt('h'),pt('g'); s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#222' stroke-width='1.1'/>")
for f,bit,col in inner: s.append(poly([pt(v) for v in f],col,"stroke='#222' stroke-width='1.1' stroke-linejoin='round'"))
def bit_at(f,bit,col,op=1):
    q=[pt(v) for v in f]; cx=sum(x for x,y in q)/3; cy=sum(y for x,y in q)/3
    if f==('e','c','a'): cy+=1
    fill='#000'
    return f"<text x='{cx:.1f}' y='{cy+5:.1f}' font-size='14' font-weight='700' text-anchor='middle' fill='{fill}' fill-opacity='{op}' stroke='{"none" if col==F0 else "#fff"}' stroke-width='3' paint-order='stroke'>{bit}</text>"
(ax,ay),(cx_,cy_)=pt('a'),pt('c')
s.append(f"<line x1='{ax}' y1='{ay}' x2='{cx_}' y2='{cy_}' stroke='#000' stroke-width='2.6'/>")
for f,bit,col in inner: s.append(bit_at(f,bit,col))
# base rungs (old names)
def dashed(u,v,frac=1.0):
    (x1,y1),(x2,y2)=pt(u),pt(v); x2=x1+(x2-x1)*frac; y2=y1+(y2-y1)*frac
    return f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#d9480f' stroke-width='4.6' stroke-linecap='round'/>"
s.append(dashed('b','h')); s.append(dashed('a','e')); s.append(dashed('h','o1',0.5))
(rx,ry),(bx,by)=pt('r'),pt('b')
s.append(dashed('r','b'))
for v,new in ren.items():
    x,y=pt(v)
    if v=='r': s.append(f"<circle cx='{x}' cy='{y}' r='11' fill='#000'/><text x='{x}' y='{y+5}' font-size='14' font-weight='700' fill='#fff' text-anchor='middle'>r</text>")
    else: s.append(f"<circle cx='{x}' cy='{y}' r='10' fill='#fff' stroke='#000' stroke-width='1.2'/><text x='{x}' y='{y+5}' font-size='13' text-anchor='middle'>{new}</text>")
# tree: no boxes. A child hangs from the 1-face of its parent that lies across the child's first lining edge p0p1
TX=840; FS=17; CW=FS*0.602                      # monospace digit width
nodes={'root':(TX,TY-10,'∅','\u2009(root)','1111',F0,False),'1':(TX-110,TY+100,'1','','011011011',F1,False),
       '2':(TX+110,TY+100,'2','','000',F2,False),'11':(TX-110,TY+210,'1.1','','011011011011011011',None,True)}
hang={('root','1'):1,('root','2'):2,('1','11'):2}  # parent digit (1-based) the child hangs from
def dx(node,k):                                   # centre x of digit k of a node's word
    x,y,_,_,w,_,_=nodes[node]; return x-len(w)*CW/2+(k-0.5)*CW
for (a,b),k in hang.items():
    ux=dx(a,k); uy=nodes[a][1]+14; x2,y2=nodes[b][:2]; top=y2-30
    s.append(f"<line x1='{ux-CW/2+0.5:.1f}' y1='{uy}' x2='{ux+CW/2-0.5:.1f}' y2='{uy}' stroke='#000' stroke-width='2'/>")
    s.append(f"<path d='M{ux:.1f} {uy} V{(uy+top)/2:.1f} H{x2} V{top}' fill='none' stroke='#000' stroke-width='1.3'/>")
x,y=nodes['11'][:2]
s.append(f"<line x1='{x}' y1='{y+16}' x2='{x}' y2='{y+34}' stroke='#888' stroke-width='1.3'/><text x='{x}' y='{y+50}' font-size='16' text-anchor='middle'>⋮</text>")
for k,(x,y,addr,note,word,col,partial) in nodes.items():
    s.append(f"<text x='{x}' y='{y-12}' font-size='16' font-weight='700' font-style='italic' text-anchor='middle'>T<tspan font-size='12' dy='4' font-style='normal'>{addr}</tspan><tspan dy='-4' font-size='13' font-weight='400' font-style='normal'>{note}</tspan></text>")
    s.append(f"<text x='{x}' y='{y+10}' font-size='{FS}' text-anchor='middle' font-family='DejaVu Sans Mono, monospace' fill='{'#666' if partial else '#000'}'>{("<tspan fill='#000'>"+word[0]+'</tspan>'+word[1:]) if partial else word}</text>")
    if col: s.append(f"<rect x='{x-len(word)*CW/2-22:.1f}' y='{y-3}' width='13' height='13' fill='{col}' stroke='#000' stroke-width='0.8'/>")
x,y=nodes['11'][:2]
s.append(f"<text x='{x+len(nodes['11'][4])*CW/2+10:.1f}' y='{y+9}' font-size='12' fill='#555'>not fully drawn</text>")
for y,lab in [(TY-10,'depth 1'),(TY+100,'depth 2'),(TY+210,'depth 3')]:
    s.append(f"<text x='{TX-290}' y='{y+5}' font-size='12' fill='#555'>{lab}</text>")
s.append("</svg>")
s[0]=f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 {Y0:.0f} {W} {Y1-Y0:.0f}' width='{W}' height='{Y1-Y0:.0f}' {FONT}>"
s[1]=f"<rect x='0' y='{Y0:.0f}' width='{W}' height='{Y1-Y0:.0f}' fill='white'/>"
open('fig2_root.svg','w').write('\n'.join(s))
