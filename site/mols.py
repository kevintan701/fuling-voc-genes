import math
BL=28.0; dx=BL*math.cos(math.radians(30)); dy=BL*math.sin(math.radians(30))
def render(bonds, doubles, labels, cls=''):
    segs=[]
    for a,b in bonds: segs.append((a,b))
    for a,b,side in doubles:
        vx,vy=b[0]-a[0],b[1]-a[1]; L=math.hypot(vx,vy); nx,ny=-vy/L*4.6*side, vx/L*4.6*side
        t=0.14
        segs.append(((a[0]+vx*t+nx,a[1]+vy*t+ny),(b[0]-vx*t+nx,b[1]-vy*t+ny)))
    xs=[p[0] for s in segs for p in s]+[l[0] for l in labels]; ys=[p[1] for s in segs for p in s]+[l[1] for l in labels]
    pad=16; x0,y0=min(xs)-pad-8,min(ys)-pad; w,h=max(xs)-x0+pad+8,max(ys)-y0+pad
    out=[f'<svg class="mol {cls}" viewBox="{x0:.1f} {y0:.1f} {w:.1f} {h:.1f}" role="img" aria-hidden="true">']
    for i,(a,b) in enumerate(segs):
        out.append(f'<line class="bond" pathLength="1" style="--i:{i}" x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}"/>')
    for x,y,t,anc in labels:
        out.append(f'<text x="{x:.1f}" y="{y+4.5:.1f}" text-anchor="{anc}">{t}</text>')
    out.append('</svg>'); return ''.join(out)
def to(a,l,f=0.58): return (a,(a[0]+(l[0]-a[0])*f,a[1]+(l[1]-a[1])*f))
def chain(n,first_up):
    return [(i*dx,(0 if (i%2==0)==first_up else dy)) for i in range(n)]
def octenol():
    p=chain(8,False); b=[(p[i],p[i+1]) for i in range(7)]
    L=(p[2][0],p[2][1]+BL*0.95); b.append(to(p[2],L))
    return render(b,[(p[0],p[1],1)],[(L[0],L[1],'OH','middle')])
def octanone():
    p=chain(8,True); b=[(p[i],p[i+1]) for i in range(7)]
    L=(p[2][0],p[2][1]-BL*0.95); s=to(p[2],L); b.append(s)
    return render(b,[(s[0],s[1],1)],[(L[0],L[1],'O','middle')])
def octanol():
    p=chain(8,True); b=[(p[i],p[i+1]) for i in range(7)]
    L=(p[2][0],p[2][1]-BL*0.95); b.append(to(p[2],L))
    return render(b,[],[(L[0],L[1],'OH','middle')])
def z5octenol():
    p=[(0,0),(dx,dy),(2*dx,0),(3*dx,dy),(4*dx,0),(4*dx+BL,0),(5*dx+BL,dy),(6*dx+BL,0)]
    b=[(p[i],p[i+1]) for i in range(7)]
    L=(-dx*0.95,dy*0.95); b.append(to(p[0],L,0.5))
    return render(b,[(p[4],p[5],1)],[(L[0],L[1],'HO','end')])
def ring():
    v=[(BL*math.cos(math.radians(60*k)),BL*math.sin(math.radians(60*k))) for k in range(6)]
    b=[(v[k],v[(k+1)%6]) for k in range(6)]
    for k in (0,2,4):
        a,c=v[k],v[(k+1)%6]; b.append(((a[0]*.76+(c[0]-a[0])*.08, a[1]*.76+(c[1]-a[1])*.08),(c[0]*.76-(c[0]-a[0])*.08, c[1]*.76-(c[1]-a[1])*.08)))
    return v,b
def phenylacetaldehyde():
    v,b=ring(); c1=(BL+dx,-dy); c2=(BL+2*dx,0); L=(BL+3*dx,-dy)
    b+= [(v[0],c1),(c1,c2)]; s=to(c2,L,0.62); b.append(s)
    return render(b,[(s[0],s[1],-1)],[(L[0]+2,L[1]-1,'O','middle')])
def phenylglyoxal():
    v,b=ring(); c1=(BL+dx,-dy); c2=(BL+2*dx,0); L1=(c1[0],c1[1]-BL*0.95); L2=(BL+3*dx,-dy)
    b+= [(v[0],c1),(c1,c2)]; s1=to(c1,L1); s2=to(c2,L2,0.62); b+=[s1,s2]
    return render(b,[(s1[0],s1[1],1),(s2[0],s2[1],-1)],[(L1[0],L1[1],'O','middle'),(L2[0]+2,L2[1]-1,'O','middle')])
MOLS={'octenol':octenol(),'octanone':octanone(),'octanol':octanol(),'z5':z5octenol(),'paa':phenylacetaldehyde(),'pgo':phenylglyoxal()}
