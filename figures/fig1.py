# fig1.py  version 3.2  (2026-12-13: base rungs solid orange instead of dashed; no other dashed lines, so dashes mean X-edges only)
word="011011011"
PN=["a","b","d","a"]; CN=["i","h","g","f","e","j","i"]   # T1 of Figure 2
dx=56; y_c=70; y_p=190; x0=150
L=dx*len(word); n0=word.count('0'); n1=word.count('1')
S=2*dx
x0=x0+max(0,S/2*(word.count('1')-word.count('0')))   # every face is cut by the mid-line in a section of width S/2 = dx, in word order
Px=[x0+i*S for i in range(n0+1)]; Cx=[x0+S/2*(n0-n1)+j*S for j in range(n1+1)]
P=[(Px[0],y_p)]; C=[(Cx[0],y_c)]; faces=[]
for b in word:
    if b=='0':
        new=(Px[len(P)],y_p); faces.append((P[-1],new,C[-1],'0')); P.append(new)
    else:
        new=(Cx[len(C)],y_c); faces.append((P[-1],C[-1],new,'1')); C.append(new)
W=int(max(P[-1][0],C[-1][0])+150); H=320
F="font-family='Lato, Helvetica, Arial, sans-serif'"
s=[f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {F}>",
   "<rect width='100%' height='100%' fill='white'/>",
   "<defs><marker id='ar' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='7' markerHeight='7' orient='auto'><path d='M0 0L10 5L0 10z' fill='#444'/></marker></defs>"]
for a,b,c,bit in faces:
    s.append(f"<polygon points='{a[0]},{a[1]} {b[0]},{b[1]} {c[0]},{c[1]}' fill='#ececec' stroke='#222' stroke-width='1.2'/>")
    ym=(y_c+y_p)/2   # middle of the face's section on the mid-line
    xs=sorted(set([a[0],b[0],c[0]]),key=lambda v:v)
    if bit=='0': cx=(a[0]+b[0]+2*c[0])/4
    else: cx=(2*a[0]+b[0]+c[0])/4
    cy=ym+(3 if bit=='0' else -3)
    s.append(f"<text x='{cx}' y='{cy+6}' font-size='17' font-weight='700' text-anchor='middle'>{bit}</text>")
# rails
s.append(f"<polyline points='{' '.join(f'{x},{y}' for x,y in P)}' fill='none' stroke='#000' stroke-width='3'/>")
s.append(f"<polyline points='{' '.join(f'{x},{y}' for x,y in C)}' fill='none' stroke='#000' stroke-width='3'/>")
# base rung
s.append(f"<line x1='{P[0][0]}' y1='{P[0][1]}' x2='{C[0][0]}' y2='{C[0][1]}' stroke='#d9480f' stroke-width='4.5' stroke-linecap='round'/>")
s.append(f"<line x1='{P[-1][0]}' y1='{P[-1][1]}' x2='{C[-1][0]}' y2='{C[-1][1]}' stroke='#d9480f' stroke-width='4.5' stroke-linecap='round'/>")
for i,(x,y) in enumerate(P):
    s.append(f"<circle cx='{x}' cy='{y}' r='4.5' fill='#000'/><text x='{x}' y='{y+24}' font-size='14' text-anchor='middle' font-weight='700'>{PN[i]}</text><text x='{x}' y='{y+40}' font-size='12' fill='#555' text-anchor='middle'>p<tspan font-size='9' dy='3'>{i % (len(P)-1)}</tspan></text>")
for i,(x,y) in enumerate(C):
    s.append(f"<circle cx='{x}' cy='{y}' r='4.5' fill='#000'/><text x='{x}' y='{y-13}' font-size='14' text-anchor='middle' font-weight='700'>{CN[i]}</text><text x='{x}' y='{y-31}' font-size='12' fill='#555' text-anchor='middle'>c<tspan font-size='9' dy='3'>{i % (len(C)-1)}</tspan></text>")
s.append(f"<text x='20' y='{y_c+5}' font-size='14' font-weight='700'>childside</text><text x='20' y='{y_c+23}' font-size='12'>1-faces step here</text>")
s.append(f"<text x='20' y='{y_p+5}' font-size='14' font-weight='700'>parentside</text><text x='20' y='{y_p+23}' font-size='12'>0-faces step here</text>")
s.append(f"<text x='{(P[0][0]+C[0][0])/2-22}' y='{(y_c+y_p)/2+5}' font-size='12' text-anchor='end'>e<tspan font-size='9' dy='3'>0</tspan></text>")
# direction arrow
s.append(f"<line x1='{190}' y1='{H-50}' x2='{350}' y2='{H-50}' stroke='#444' stroke-width='1.5' marker-end='url(#ar)'/><text x='{360}' y='{H-46}' font-size='12' fill='#444'>direction of travel</text>")
s.append(f"<text x='{W/2+60}' y='{H-46}' font-size='16'>w(T<tspan font-size='11' dy='4'>1</tspan><tspan dy='-4'>)</tspan> = <tspan font-family='DejaVu Sans Mono, monospace' font-weight='700' letter-spacing='2'>{word}</tspan></text>")
s.append(f"<text x='{(P[-1][0]+C[-1][0])/2+22}' y='{(y_c+y_p)/2+5}' font-size='12'>e<tspan font-size='9' dy='3'>0</tspan></text><text x='{max(P[-1][0],C[-1][0])+30}' y='{(y_c+y_p)/2-4}' font-size='12' fill='#444'>same rung:</text><text x='{max(P[-1][0],C[-1][0])+30}' y='{(y_c+y_p)/2+12}' font-size='12' fill='#444'>the ring</text><text x='{max(P[-1][0],C[-1][0])+30}' y='{(y_c+y_p)/2+28}' font-size='12' fill='#444'>closes</text>")
s.append("</svg>")
open('fig1_strip.svg','w').write('\n'.join(s))
print(len(P),len(C),W)
