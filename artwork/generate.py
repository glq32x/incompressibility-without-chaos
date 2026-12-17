# Copyright 2026 Liqun Gao
# SPDX-License-Identifier: CC-BY-NC-4.0
# https://creativecommons.org/licenses/by-nc/4.0/
"""Rebuild six figures for Temporal Rank. Run with python generate.py."""
import csv,math,sys,subprocess,shutil,argparse,tempfile
from pathlib import Path
from math import cos,sin,pi,sqrt,acos,degrees
import numpy as np
ROOT=Path(__file__).resolve().parent
SRC=ROOT/'tikz'
FIG=ROOT.parent/'figures'
DATA=ROOT/'data'
for folder in [SRC,FIG,DATA]:folder.mkdir(exist_ok=True)
HEADER=(ROOT/'header.tex.in').read_text(encoding='utf-8')
FOOTER=(ROOT/'footer.tex.in').read_text(encoding='utf-8')
ops=[]
def raw(s):ops.append(s)
def xy(x,y):return f"({x:.4f},{-y:.4f})"
def line(x,y,u,v,style='axis'):raw(r'\draw['+style+'] '+xy(x,y)+' -- '+xy(u,v)+';')
def label(x,y,s,style=''):raw(r'\node['+style+'] at '+xy(x,y)+' {'+s+'};')
def circle(x,y,r,style='fill=ink'):raw(r'\path['+style+'] '+xy(x,y)+f' circle[radius={r:.4f}pt];')
def path(a,style,close=False):
    raw(r'\path['+style+'] '+' -- '.join(xy(x,y)for x,y in a)+(' -- cycle' if close else '')+';')
def curve(a,style):
    raw(r'\draw['+style+'] plot coordinates {\n'+'\n'.join(xy(x,y) for x,y in a)+'\n};')
def heading(x,s):label(x,12,s,'head')
def panel_rule(x,y):line(x,5,x,y,'guide')
def disk(x,y,color,size=3.1):circle(x,y,size,'fill='+color+',draw=white,line width=.65pt')
def ring(x,y,color,size=2.6):circle(x,y,size,'fill=white,draw='+color+',line width=1.1pt')
def save(name,h):
    tex=(HEADER+'\n'.join(ops)+'\n'+FOOTER).replace('HEIGHT',str(h))
    (SRC/(name+'.tex')).write_text(tex,encoding='utf-8')
    ops.clear()
def points(fn,lo,hi,n):return [fn(t) for t in np.linspace(lo,hi,n)]
def axes(rect,xr,yr,xt,yt,xlab,ylab='',xpad=24,ypad=27,grid=True):
    a,b,c,d=rect
    X=lambda x:a+(c-a)*(x-xr[0])/(xr[1]-xr[0])
    Y=lambda y:d-(d-b)*(y-yr[0])/(yr[1]-yr[0])
    for v,t in yt:
        if grid and v>yr[0]+1e-8:line(a,Y(v),c,Y(v),'guide')
        line(a-2,Y(v),a,Y(v));label(a-5,Y(v),t,'small,anchor=east')
    for v,t in xt:
        line(X(v),d,X(v),d+2);label(X(v),d+9,t,'small')
    line(a,b,a,d);line(a,d,c,d)
    if xlab:label((a+c)/2,d+xpad,xlab)
    if ylab:label(a-ypad,(b+d)/2,ylab,'rotate=90')
    return X,Y
def ticks(*vals):return [(i,'$'+f'{i:g}'+'$') for i in vals]
def key(x,y,labels,spacing=80):
    for j,(lab,sty) in enumerate(labels):
        u=x+j*spacing;line(u,y,u+17,y,sty);label(u+21,y,lab,'anchor=west')
def csvout(name,titles,rows):
    with (DATA/name).open('w',encoding='ascii',newline='')as f:
        w=csv.writer(f);w.writerow(titles);w.writerows(rows)
def rank_errors(grid,n,r=2):
    # <B_t,B_u> for F_t=cos(2 pi t (x+y)), uniform x,y on [0,1].
    # Take real parts of the product of centered complex exponentials.
    nodes,weights=np.polynomial.legendre.leggauss(n)
    rw=np.sqrt(weights/2)
    def h(a,b):return np.cos(2*pi*(a-b))*(np.sinc(a-b)-np.sinc(a)*np.sinc(b))**2
    for T in grid:
        t=(nodes+1)*(T/2)
        M=(h(t[:,None],t)+h(t[:,None],-t))/2
        vals=np.linalg.eigvalsh(M*rw[:,None]*rw)
        assert vals.min()>-2e-12
        yield math.sqrt(max(0,math.fsum(vals[:-r])))
def fig1():
    heading(4,'(a)  Scale and phase')
    heading(177,'(b)  Tidal coupling')
    heading(345,'(c)  Fixed-rank error')
    panel_rule(168,166);panel_rule(336,166)
    # 1.5 inner periods, equal initial phase; lambda is the radius ratio.
    x,y,r,lam=81,87,47,1.12
    fast=pi;slow=3*pi*lam**(-1.5)-2*pi
    def pos(a,R):return x+R*cos(a),y-R*sin(a)
    for R,col,ang,sty in [(r*lam,'rust',slow,'two'),(r,'ocean',fast,'one')]:
        circle(x,y,R,sty)
        line(x,y,*pos(ang,R),'draw='+col+',line width=.75pt')
        disk(*pos(ang,R),col,3.5)
        ring(*pos(0,R),col,2.1)
        curve(points(lambda t:pos(t,R),-1.03,-.64,24),'draw='+col+',line width=1.1pt,arr')
    circle(x,y,2.1)
    curve(points(lambda t:pos(t,22),slow,fast,34),'draw=ink,line width=.7pt')
    label(*pos((fast+slow)/2,33),r'$\Delta\varphi$')
    label(147,76,'$t=0$','small')
    label(21,77,'$T$','text=ocean')
    label(*pos(slow,r*lam+9),'$T$','text=rust')
    label(85,105,r'$\omega\propto a^{-3/2}$','small')
    key(16,157,[('Faster','one'),('Slower','two')],71)
    m3=(191,88);m1=(260,114);m2=(309,56)
    for x,y in [m1,m2]:line(*m3,x,y,'guide,dash pattern=on 2pt off 2pt')
    line(*m1,305,61,'draw=muted,line width=.85pt,arr')
    label(295,91,r'$\mathbf q$')
    for x,y in [m1,m2]:
        dx=m3[0]-x;dy=m3[1]-y
        sc=47*math.dist(m1,m3)**2/math.hypot(dx,dy)**3
        line(x,y,x+dx*sc,y+dy*sc,'draw=rust,line width=1.8pt,arr')
    for k,(u,v),R,col,dy in [(3,m3,7,'sun',16),(1,m1,4.5,'ocean',14),(2,m2,4.5,'ocean',-13)]:
        disk(u,v,col,R);label(u,v+dy,'$m_'+str(k)+'$')
    label(230,118,r'$\mathbf{g}_{3\to 1}$','text=rust')
    label(282,47,r'$\mathbf{g}_{3\to 2}$','text=rust')
    label(252,157,r'$\mathbf A=\mathbf g_{3\to 2}-\mathbf g_{3\to 1}$')
    Ts=np.linspace(0,8,161)
    errors=list(rank_errors(Ts,96))
    check=list(rank_errors(Ts[::10],144))
    assert max(abs(np.array(check)-errors[::10]))<5e-9
    csvout('rank2.csv',['window_T','optimal_rms_r2'],zip(Ts,errors))
    X,Y=axes((377,39,501,132),(0,8),(0,.7),ticks(0,2,4,6,8),ticks(0,.2,.4,.6),
             'Window length, $T$',r'Best RMS error',25,28)
    path([(X(0),Y(0))]+[(X(t),Y(v))for t,v in zip(Ts,errors)]+[(X(8),Y(0))],'fill=pale',True)
    line(X(0),Y(0),X(8),Y(0))
    for v in [.2,.4,.6]:line(X(0),Y(v),X(8),Y(v),'guide')
    curve([(X(t),Y(v))for t,v in zip(Ts,errors)],'one')
    for t,dx,dy in [(1,18,0),(8,-12,-11)]:
        val=errors[20*t];disk(X(t),Y(val),'ocean',3.0)
        label(X(t)+dx,Y(val)+dy,'$%.2f$'%val,'small,text=ocean')
    label(381,29,'Cosine family, $r=2$','small,anchor=west,text=muted')
    save('fig1_mechanism',169)

def fig2():
    heading(5,'(a)  Equilateral triangle')
    heading(257,'(b)  Rectangle')
    panel_rule(242,145)
    # Both configurations use the same unit length on the page.
    L=78;h=sqrt(3)/2*L
    for vertices in [[(118,119-h),(118-L/2,119),(118+L/2,119)],
                     [(299,119-L),(299,119),(299+2*L,119),(299+2*L,119-L)]]:
        path(vertices,'fill=pale,draw=ocean,line width=1.15pt',True)
        for j,(x,y) in enumerate(vertices):
            disk(x,y,'rust' if j==0 else 'ocean',4)
            label(x,y+(-12 if j in [0,3] else 11),'$z$' if not j else '$s_'+str(j)+'$')
    label(118,95,r'$\Delta=3/2$')
    label(377,80,r'$\Delta=3$')
    for x,y,t in [(89,81,1),(147,81,1),(118,129,1),(377,129,2),(466,80,1)]:
        label(x,y,'$%d$'%t,'text=muted')
    save('fig2_terminals',144)
def fig3():
    X,Y=axes((49,16,495,144),(0,1.35),(0,3.16),ticks(0,.25,.5,.75,1,1.25),ticks(0,.75,1.5,2.25,3),
             r'Growth exponent $\beta$ of the term budget $J=\lfloor T^\beta\rfloor$',r'Coefficient of $\log_2 T$',25,38)
    for r in [.5,1]:
        line(X(r),Y(0),X(r),Y(3.12),'draw=muted,line width=.55pt,dash pattern=on 2.5pt off 2.5pt')
    for col,s,delta in [('ocean','one',3),('rust','two',1.5)]:
        line(X(0),Y(delta),X(1),Y(0),s)
        disk(X(.5),Y(delta/2),col)
        label(X(.5)+7,Y(delta/2)-6,'$%g$'%(delta/2),'anchor=west,text='+col)
    line(X(1),Y(0),X(1.35),Y(0),'one')
    line(X(1),Y(0),X(1.35),Y(0),'two')
    label(X(.5)+6,Y(2.89),r'$J=\lfloor\sqrt{T}\rfloor$','text=muted,anchor=west')
    key(267,41,[(r'Rectangle, $\Delta=3$','one')])
    key(267,58,[(r'Triangle, $\Delta=3/2$','two')])
    label(X(1.175),Y(.64),'Both layouts','small,text=muted')
    label(X(1.175),Y(.31),'$0$ for '+r'$\beta\geq1$','small,text=muted')
    csvout('cost.csv',['beta','triangle','rectangle'],((b,1.5*max(1-b,0),3*max(1-b,0))for b in np.linspace(0,1.35,136)))
    save('fig3_cost',179)
def figF1():
    heading(5,'(a)  Relative positions')
    heading(238,'(b)  Radial tide')
    panel_rule(224,155)
    bx,by=141,86;a=math.radians(36)
    def at(d):return bx+d*cos(a),by-d*sin(a)
    line(22,by,bx-2,by,'one,arr')
    line(bx,by,211,by,'axis,dashed')
    line(*at(-44),*at(77),'draw=rust,line width=1.4pt')
    line(*at(34),*at(58),'draw=rust,line width=1.4pt,arr')
    curve(points(lambda t:(bx+28*cos(t),by-28*sin(t)),0,a,30),'axis')
    for loc,col,size in [((22,by),'sun',8),(at(-44),'ocean',6),(at(77),'muted',4.2),((bx,by),'ink',2.7)]:disk(*loc,col,size)
    label(22,104,'Sun')
    label(105,129,'Earth')
    label(197,29,'Moon')
    line(143,90,157,107,'axis')
    label(169,115,'Barycenter','small')
    label(79,76,r'$\mathbf R$','text=ocean')
    label(160,57,r'$\mathbf q$','text=rust')
    label(178,74,r'$\psi$')
    X,Y=axes((267,36,497,128),(0,180),(-1.1,2.08),ticks(0,45,90,135,180),ticks(-1,0,1,2),
             r'Angle $\psi$ (degrees)',r'$3\cos^2\!\psi-1$',24,27,False)
    root=degrees(acos(1/sqrt(3)))
    f=lambda t:3*cos(math.radians(t))**2-1
    for lo,hi,col,fill,name in [(0,root,'ocean','pale','Stretch'),(root,180-root,'rust','warm','Compress'),(180-root,180,'ocean','pale','Stretch')]:
        pts=points(lambda a:(X(a),Y(f(a))),lo,hi,90)
        path([(X(lo),Y(0))]+pts+[(X(hi),Y(0))],'fill='+fill,True)
        curve(pts,'draw='+col+',line width=1.45pt')
        if name=='Stretch':label(X(20 if lo==0 else 160),Y(.52),name,'small,text='+col)
        else:label(X(90),Y(-.41),name,'small,text='+col)
    line(X(0),Y(0),X(180),Y(0))
    for a in [root,180-root]:
        disk(X(a),Y(0),'ink',2.25)
        label(X(a)+(10 if a<90 else -10),Y(0)-12,'$%.1f'%a+r'^\circ$','small,text=muted')
    csvout('tide.csv',['psi_degrees','radial_factor'],((a,f(a)) for a in np.linspace(0,180,361)))
    save('figF1_radial_tide',162)
def figF2():
    heading(5,'(a)  Phase accumulation')
    heading(263,'(b)  Orthogonal snapshots')
    panel_rule(253,160)
    for j in [0,1]:
        X,Y=axes((36+258*j,47,239+258*j,130),(0,10 if j==0 else 1),(-1.12,1.12),
               ticks(0,2,4,6,8,10) if not j else ticks(0,.25,.5,.75,1),ticks(-1,0,1),
               'Time, $t$' if not j else r'Fractional part, $s=\{x+y\}$',r'$F_t$' if not j else r'$F_n$',24,27)
        fs=(1,1.05) if not j else (1,4)
        xs=np.linspace(0,10 if j==0 else 1,841 if not j else 321)
        ys=[np.cos(2*pi*f*xs) for f in fs]
        key(43+258*j,31,[(('$x+y=' if not j else '$n=')+('%g$'%f),sty)for f,sty in zip(fs,['one','two'])],98)
        for k,sty in enumerate(['one','two']):
            curve([(X(t),Y(v))for t,v in zip(xs,ys[k])],sty+',line width=1.1pt')
        if not j:
            for val,col in [(1,'ocean'),(-1,'rust')]:disk(X(10),Y(val),col,2.8)
        csvout(['cosine_phase.csv','cosine_snapshots.csv'][j],[['t','f1','f1.05'],['s','n1','n4']][j],zip(xs,*ys))
    save('figF2_cosines',165)
def figF3():
    heading(5,'(a)  Two coordinate systems')
    heading(200,'(b)  Amplitude-dependent period')
    panel_rule(185,169)
    cx,cy=89,97
    def contour(t):
        R=53/(1+sin(2*t)**2)**.25
        return (cx+R*cos(t),cy-R*sin(t))
    path(points(contour,0,2*pi,300),'fill=pale,draw=ink,line width=1pt',True)
    for a,t,col in [(0,'x','ocean'),(pi/2,'y','ocean'),(pi/4,'u','rust'),(-pi/4,'v','rust')]:
        u,v=cos(a),-sin(a)
        line(cx-63*u,cy-63*v,cx+63*u,cy+63*v,'draw='+col+',line width=.85pt,st')
        label(cx+71*u,cy+71*v,'$'+t+'$','text='+col)
    label(134,158,'$V=1$','small')
    X,Y=axes((226,49,500,139),(0,5),(-1.14,1.14),ticks(0,1,2,3,4,5),ticks(-1,0,1),
             'Time, $t/P_1$',r'$u_A(t)/A$',24,26)
    key(250,33,[('$A=1.0$','one'),('$A=1.1$','two')],108)
    # Fourier expansion of cn(4K tau | 1/2); nome exp(-pi). Normalize at zero.
    ns=np.arange(12);qn=np.exp(-pi*(ns+.5));coeff=qn/(1+qn**2);coeff/=sum(coeff)
    tau=np.linspace(0,5,711)
    def osc(A):return np.cos(np.outer(tau,2*pi*A*(2*ns+1)))@coeff
    for A,sty in [(1.,'one'),(1.1,'two')]:
        values=osc(A)
        curve([(X(t),Y(v)) for t,v in zip(tau,values)],sty)
    csvout('quartic.csv',['t_over_P1','amplitude_1','amplitude_1.1'],zip(tau,osc(1),osc(1.1)))
    save('figF3_quartic',174)
if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--source-only',action='store_true')
    args.add_argument('--export',action='store_true',help='Also export outlined SVGs and 600 dpi PNGs via pdftocairo')
    opt=args.parse_args()
    for fn in [fig1,fig2,fig3,figF1,figF2,figF3]:fn()
    if not opt.source_only:
        for tex in sorted(SRC.glob('fig*.tex')):
            with tempfile.TemporaryDirectory(dir=ROOT, prefix='tex-') as folder:
                subprocess.run(['xelatex','-interaction=nonstopmode','-halt-on-error',str(tex)],cwd=folder,check=True)
                pdf=FIG/(tex.stem+'.pdf')
                shutil.copyfile(Path(folder)/pdf.name,pdf)
            if opt.export:
                for ext in ['png','svg']:
                    dest=ROOT/ext;dest.mkdir(exist_ok=True)
                    extra=['-r','600','-singlefile'] if ext=='png' else []
                    subprocess.run(['pdftocairo','-'+ext,*extra,str(pdf),str(dest/(tex.stem if ext=='png' else tex.stem+'.svg'))],check=True)
