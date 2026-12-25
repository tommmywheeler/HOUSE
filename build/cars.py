from geo import *
import geo
U=.008;P=.0032
def carmats():
    for n,c,r,m in (('p_grey','#b4b8bb',.22,0),('p_mgrey','#7f878e',.20,0),('p_dgrey','#3f4348',.25,0),('p_black','#121316',.25,0),('p_red','#b3121a',.2,0),('p_blue','#0f63b8',.2,0),('p_orange','#e8650e',.2,0),('p_yellow','#f5b800',.2,0),('p_pink','#e2358f',.2,0),('p_white','#eeeeea',.2,0),('p_navy','#1a2c50',.22,0),('p_green','#0d7a4a',.2,0),('p_cream','#f2e3b8',.15,0),('p_tail','#e01616',.12,0),('p_amber','#ff9a1a',.12,0),('p_tyre','#0c0c0d',.8,0),('p_rim','#c9cbce',.25,.9),('p_chrome','#e2e2e2',.12,1),('p_glass','#0b1016',.05,0)): mat(n,c,r,m)
def hexa(b,t,m):
    # b,t: four corners each (x,s,z), same winding
    v=np.array(list(b)+list(t),float);c=v.mean(0)
    for f in ((0,1,2,3),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)):
        q=v[list(f)];n=np.cross(q[2]-q[0],q[3]-q[1]);l=np.linalg.norm(n)
        if l<1e-12: continue
        n/=l;n*=np.sign(n@(q.mean(0)-c)) or 1
        # tiny inset edge so parts catch the light
        i=q+(q.mean(0)-q)*min(.12,.00045/max(1e-6,np.linalg.norm(q-q.mean(0),axis=1).min()));V=np.vstack([i,q+(-n)*.0003]);N=np.vstack([np.repeat(n[None],4,0),n+(q-c)/np.linalg.norm(q-c,axis=1,keepdims=True)*.7])
        F=[(0,1,2),(0,2,3)]+[x for a in range(4) for x in ((a,(a+1)%4,4+(a+1)%4),(a,4+(a+1)%4,4+a))];add(m,V,N,F,None,False)
def bx(x0,s0,z0,x1,s1,z1,m,b=.0004): box(x0,s0,z0,x1,s1,z1,m,b,lm=False)
def sym(f): f(1);f(-1)
def stud(x,s,z,m): lathe(x,s,[(.0024,z),(.0024,z+.0014),(.0022,z+.0017),(0,z+.0017)],m,12)
def ring(x,s0,s1,z,r0,r1,m,a0=0,a1=2*np.pi,n=28):
    a=np.linspace(a0,a1,n);c,s=np.cos(a),np.sin(a);g=lambda r,y:np.stack([x+r*c,np.full(n,y),z+r*s],-1);rad=np.stack([c,0*c,s],-1)
    I=np.arange(n)
    def st(A,B,NA):
        V=np.vstack([A,B]);N=np.vstack([NA,NA]);F=[f for i in range(n-1) for f in ((i,i+1,n+i+1),(i,n+i+1,n+i))];add(m,V,N,F,None,False)
    st(g(r1,s0),g(r1,s1),rad);sg=np.sign(s1-s0);st(g(r0,s1),g(r1,s1),np.tile([0,sg,0],(n,1)));st(g(r0,s0),g(r1,s0),np.tile([0,-sg,0],(n,1)))
    if r0>0: st(g(r0,s0),g(r0,s1),-rad)
WH={};CUR=[None]
def wheel(x,s,r,w,rim='p_rim',sp=8):
    old=geo.OUT;geo.OUT={};wheel_(x,s,r,w,rim,sp);WH[CUR[0]].append((x,s,r,{k[0]:v for k,v in geo.OUT.items()}));geo.OUT=old
def wheel_(x,s,r,w,rim,sp):
    sg=np.sign(s);a,b=s-sg*w/2,s+sg*w/2
    ring(x,a,b,r,r*.70,r,'p_tyre');ring(x,b,b+sg*.0004,r,r*.72,r*.93,'p_tyre');ring(x,b-sg*.004,b-sg*.0036,r,0,r*.72,'p_black');ring(x,b-sg*.004,b-sg*.0004,r,r*.64,r*.73,rim)
    for i in range(sp):
        t=i*2*np.pi/sp;d=np.array([np.cos(t),0,np.sin(t)]);o=np.array([x,b-sg*.0014,r]);cyl(o,o+d*r*.68,.0011 if sp<9 else .0007,rim,n=5,cap=False)
    cyl((x,b-sg*.002,r),(x,b+sg*.0002,r),.0024,rim,n=12);ring(x,b-sg*.0035,b-sg*.0030,r,r*.18,r*.52,'p_chrome')
    for i in range(5): q=i*2*np.pi/5+.3;cyl((x+.0036*np.cos(q),b-sg*.0008,r+.0036*np.sin(q)),(x+.0036*np.cos(q),b-sg*.0001,r+.0036*np.sin(q)),.0005,'p_black',n=6)
    for i in range(26):
        q=i*2*np.pi/26;R=np.array([[np.cos(q),0,-np.sin(q)],[0,1,0],[np.sin(q),0,np.cos(q)]])
        for lo,hi,o in ((.08,.46,0),(.54,.92,.5)): 
            q2=q+o*2*np.pi/26;R=np.array([[np.cos(q2),0,-np.sin(q2)],[0,1,0],[np.sin(q2),0,np.cos(q2)]]);box(x-.0009,a+(b-a)*lo,2*r-.0006,x+.0009,a+(b-a)*hi,2*r+.0005,'p_tyre',.0002,R=R,c=(x,0,r))
def arch(x,sg,r,m,w=.0105,y=.0325,t=.0042): ring(x,sg*(y-w),sg*y,r,r+.0012,r+.0012+t,m,-.12,np.pi+.12,40);ring(x,sg*y,sg*(y+.0007),r,r+.0016,r+.0008+t*.55,m,-.12,np.pi+.12,40)
def body(st,cols,z0=.0085,seam=.00035,cw=.007):
    # st: (x, half width, deck height); three lanes so the middle can be a stripe
    for (xa,wa,za),(xb,wb,zb) in zip(st[:-1],st[1:]):
        xa-=seam;xb+=seam
        L=[(-1,-cw/wa,-1,-cw/wb),(-cw/wa,cw/wa,-cw/wb,cw/wb),(cw/wa,1,cw/wb,1)]
        for (p,q,p2,q2),m in zip(L,(cols[0],cols[1],cols[0])):
            g=.00015;b=[(xa,p*wa+g,z0),(xa,q*wa-g,z0),(xb,q2*wb-g,z0),(xb,p2*wb+g,z0)];t=[(xa,p*wa+g,za),(xa,q*wa-g,za),(xb,q2*wb-g,zb),(xb,p2*wb+g,zb)];hexa(b,t,m)
def cabin(xf,xr,rf,rr,zb,zt,w0,w1,roof,pil,stripe=None):
    b=[(xf,-w0,zb),(xf,w0,zb),(xr,w0,zb),(xr,-w0,zb)];t=[(rf,-w1,zt),(rf,w1,zt),(rr,w1,zt),(rr,-w1,zt)];hexa(b,t,'p_glass')
    bx(rr-.0006,-w1-.0006,zt-.0004,rf+.0006,w1+.0006,zt+.0018,roof)
    if stripe: bx(rr-.0008,-.007,zt+.0002,rf+.0008,.007,zt+.0021,stripe)
    for p,q in zip(b,t): cyl(p,q,.0012,pil,n=6)
    sym(lambda g:cyl(((xf+xr)/2-.002,g*w0,zb),((rf+rr)/2-.002,g*w1,zt),.0011,pil,n=6))
    sym(lambda g:cyl((xf,g*w0,zb),(xr,g*w0,zb),.0011,pil,n=6))
def driver(x,s,z,suit,hel):
    bx(x-.004,s-.0058,z,x+.004,s+.0058,z+.009,suit,.001);ball((x,s,z+.0145),.0062,hel,12,sc=(1,.95,1));ring(x,s-.0052,s+.0052,z+.0148,.0050,.0066,'p_glass',-.35,.45,8)
    sym(lambda g:cyl((x+.001,s+g*.0055,z+.0075),(x+.011,s+g*.003,z+.006),.0017,suit,n=8))
def mirror(x,s,z,m): sg=np.sign(s);cyl((x,s-sg*.004,z-.002),(x,s,z),.0008,'p_black',n=5);bx(x-.0015,s-.0028,z-.0005,x+.0025,s+.0028,z+.0032,m,.0006)
def lamp(x,s,z,r,m,rim='p_black'):
    cyl((x-.002,s,z),(x+.0004,s,z),r+.0009,rim,n=16);cyl((x,s,z),(x+.001,s,z),r,m,r*.8,n=16)
def base(wx,wr,rf,rr,m='p_black',hw=.0315): bx(-wr-.012,-.021,.0045,wx+.014,.021,.0125,m);bx(-wr+rr+.004,-hw,.0048,wx-rf-.004,hw,.0095,m)
def grey():
    f,r=.047,.047;base(f,r,.0115,.0128,'p_dgrey');rf,rr=.0115,.0128
    for s in (-1,1): wheel(f,s*.0268,rf,.0105,sp=5);wheel(-r,s*.0268,rr,.0125,sp=5);arch(f,s,rf,'p_grey');arch(-r,s,rr,'p_grey',w=.0125)
    body([(.0765,.019,.0165),(.0725,.0215,.021),(.0330,.0215,.0242),(.0300,.031,.0246),(.0150,.0312,.0250)],('p_grey','p_red'))
    body([(.0150,.0312,.0250),(-.0150,.0312,.0250),(-.0290,.0312,.0256)],('p_grey','p_red'));body([(-.0290,.0215,.0256),(-.0640,.0215,.0246),(-.0740,.0215,.0232)],('p_grey','p_red'))
    cabin(.0170,-.0400,.0035,-.0200,.0250,.0400,.0262,.0215,'p_grey','p_grey','p_red')
    # nose: wide grille, big round lamps, chrome bumper
    bx(.0745,-.0125,.0095,.0778,.0125,.0158,'p_black');[bx(.0772,-.0118,.0104+i*.0013,.0781,.0118,.0109+i*.0013,'p_chrome',.0001) for i in range(4)]
    sym(lambda g:(bx(.0700,g*.0125,.0090,.0768,g*.0300,.0205,'p_grey',.0008),lamp(.0770,g*.0185,.0150,.0036,'p_cream','p_chrome'),lamp(.0770,g*.0262,.0150,.0024,'p_cream','p_chrome')))
    bx(.0765,-.0305,.0062,.0800,.0305,.0088,'p_chrome',.0010)
    # engine poking through the bonnet
    bx(.0340,-.0085,.0235,.0560,.0085,.0275,'p_black');bx(.0365,-.0062,.0275,.0535,.0062,.0318,'p_chrome',.0008)
    for i in range(4): sym(lambda g:lathe(.0385+i*.0043,g*.0032,[(.0014,.0315),(.0014,.0340),(.0021,.0358),(.0012,.0350),(0,.0335)],'p_chrome',10))
    for i in range(4): sym(lambda g:(cyl((.0370+i*.0046,g*.0080,.0255),(.0352+i*.0046,g*.0225,.0252),.0013,'p_chrome',n=7)))
    sym(lambda g:(cyl((.0330,g*.0335,.0078),(-.0290,g*.0335,.0078),.0019,'p_chrome',n=12),cyl((-.0290,g*.0335,.0078),(-.0320,g*.0350,.0082),.0021,'p_black',n=12),mirror(.0130,g*.0325,.0272,'p_grey')))
    # tail
    bx(-.0785,-.0300,.0085,-.0735,.0300,.0190,'p_grey',.0008);hexa([(-.0660,-.0300,.0245),(-.0660,.0300,.0245),(-.0800,.0300,.0285),(-.0800,-.0300,.0285)],[(-.0660,-.0300,.0256),(-.0660,.0300,.0256),(-.0805,.0300,.0310),(-.0805,-.0300,.0310)],'p_red')
    for i in (-.0245,-.0170,.0170,.0245): cyl((-.0780,i,.0150),(-.0792,i,.0150),.0028,'p_tail',n=14)
    bx(-.0792,-.0100,.0120,-.0784,.0100,.0178,'p_dgrey');bx(-.0800,-.0305,.0060,-.0770,.0305,.0086,'p_chrome',.001);sym(lambda g:cyl((-.0740,g*.0110,.0065),(-.0815,g*.0110,.0065),.0022,'p_chrome',n=12))
    for x in (.0640,): [stud(x,s,.0222,'p_grey') for s in (-.0170,-.0095,.0095,.0170)]
    for x in (-.0520,-.0600): [stud(x,s,.0249,'p_grey') for s in (-.0170,-.0095,.0095,.0170)]
    for s in (-.0125,.0125): stud(-.0085,s,.0418,'p_grey')
def blue():
    f,r=.048,.046;rf=rr=.0118;base(f,r,rf,rr)
    for s in (-1,1): wheel(f,s*.0268,rf,.0105,'p_dgrey',10);wheel(-r,s*.0268,rr,.0120,'p_dgrey',10);arch(f,s,rf,'p_blue');arch(-r,s,rr,'p_blue',w=.012)
    body([(.0780,.0170,.0110),(.0660,.0205,.0170),(.0330,.0215,.0215),(.0300,.0310,.0200),(.0100,.0312,.0190),(-.0290,.0312,.0215),(-.0300,.0215,.0230),(-.0740,.0210,.0215)],('p_blue','p_white'))
    bx(.0700,-.0320,.0045,.0830,.0320,.0062,'p_black');sym(lambda g:(bx(.0700,g*.0310,.0045,.0830,g*.0325,.0120,'p_white'),hexa([(.0620,g*.0205,.009),(.0620,g*.0310,.009),(.0745,g*.0300,.009),(.0745,g*.0205,.009)],[(.0620,g*.0205,.0195),(.0620,g*.0310,.0190),(.0745,g*.0300,.0125),(.0745,g*.0205,.0125)],'p_blue'),bx(.0715,g*.0225,.0122,.0735,g*.0285,.0150,'p_cream')))
    cabin(.0230,-.0260,.0060,-.0110,.0205,.0345,.0185,.0135,'p_blue','p_blue','p_white')
    hexa([(-.0060,-.0011,.036),(-.0060,.0011,.036),(-.0740,.0011,.0215),(-.0740,-.0011,.0215)],[(-.0110,-.0008,.0372),(-.0110,.0008,.0372),(-.0760,.0008,.0385),(-.0760,-.0008,.0385)],'p_white')
    bx(-.0870,-.0315,.0385,-.0730,.0315,.0402,'p_black',.0006);sym(lambda g:(bx(-.0880,g*.0305,.0290,-.0720,g*.0322,.0430,'p_blue'),bx(-.0790,g*.0120,.0210,-.0765,g*.0135,.0388,'p_black'),bx(-.0765,g*.0160,.0130,-.0745,g*.0300,.0165,'p_tail'),mirror(.0210,g*.0270,.0240,'p_blue')))
    bx(-.0760,-.0300,.0060,-.0720,.0300,.0125,'p_black');[bx(-.0765+.0,s-.0006,.0045,-.0660,s+.0006,.0110,'p_dgrey') for s in np.linspace(-.024,.024,6)]
    [stud(x,s,z,'p_blue') for x,z in ((-.0440,.0225),(-.0540,.0222)) for s in (-.0160,-.0105,.0105,.0160)]
def orange():
    f,r=.045,.045;R=.0142;up=.004;bx(-.0600,-.0210,.0090,.0600,.0210,.0160,'p_black');bx(-.0270,-.0310,.0085,.0270,.0310,.0125,'p_black')
    for s in (-1,1):
        for x in (f,-r): wheel(x,s*.0275,R,.0120,'p_white',6);arch(x,s,R,'p_black',w=.0115,y=.034,t=.0035);bx(x-R-.0045 if x<0 else x-R-.0035,s*.0225,.0060,x-R-.0035 if x<0 else x-R-.0028,s*.0325,.0170,'p_red',.0002)
    body([(.0680,.0205,.0215),(.0650,.0215,.0255),(.0280,.0215,.0285),(.0270,.0310,.0288),(-.0270,.0310,.0292),(-.0275,.0215,.0292),(-.0640,.0215,.0290)],('p_orange','p_white'),z0=.0125)
    cabin(.0230,-.0610,.0110,-.0540,.0290,.0475,.0265,.0230,'p_orange','p_orange','p_white')
    sym(lambda g:(bx(.0600,g*.0130,.0130,.0690,g*.0310,.0245,'p_orange',.0008),lamp(.0690,g*.0225,.0190,.0040,'p_cream'),mirror(.0190,g*.0325,.0310,'p_black'),bx(-.0660,g*.0215,.0160,-.0640,g*.0300,.0280,'p_tail'),bx(-.0640,g*.0205,.0130,-.0580,g*.0305,.0290,'p_orange')))
    bx(.0675,-.0125,.0150,.0700,.0125,.0205,'p_black');bx(.0650,-.0310,.0085,.0720,.0310,.0130,'p_black',.0008)
    for s in (-.0150,-.0050,.0050,.0150): lamp(.0725,s,.0165,.0036,'p_cream');bx(.0040,s-.0045,.0495,.0080,s+.0045,.0580,'p_black',.0008);lamp(.0085,s,.0540,.0034,'p_cream')
    bx(-.0400,-.0150,.0494,-.0080,.0150,.0505,'p_black');[stud(x,s,.0494,'p_orange') for x in (-.0460,) for s in (-.0180,.0180,-.0110,.0110)]
    ring(-.0240,0,.0001,0,0,.001,'p_black') if 0 else lathe(-.0240,0,[(.0070,.0505),(.0128,.0510),(.0128,.0580),(.0070,.0585),(.0065,.0550),(0,.0550)],'p_tyre',24);cyl((-.024,0,.055),(-.024,0,.0565),.0062,'p_white',n=14)
    hexa([(-.0540,-.0240,.0490),(-.0540,.0240,.0490),(-.0720,.0240,.0535),(-.0720,-.0240,.0535)],[(-.0540,-.0240,.0503),(-.0540,.0240,.0503),(-.0725,.0240,.0555),(-.0725,-.0240,.0555)],'p_orange')
    [stud(.0560,s,.0263,'p_orange') for s in (-.0165,-.0100,.0100,.0165)];bx(-.0690,-.0310,.0085,-.0630,.0310,.0130,'p_black',.0008)
def yellow():
    f,r=.052,.048;R1,R2=.0122,.0138
    for s in (-1,1):
        wheel(f,s*.0275,R1,.0110,'p_dgrey',6);wheel(-r,s*.0265,R2,.0140,'p_dgrey',6)
        for z in (.0090,.0155): cyl((f+.006,s*.0070,z+.002),(f,s*.0220,z),.0009,'p_black',n=6);cyl((f-.010,s*.0085,z+.002),(f,s*.0220,z),.0009,'p_black',n=6);cyl((-r+.012,s*.0100,z+.003),(-r,s*.0195,z+.001),.0010,'p_black',n=6)
        hexa([(.0180,s*.0100,.006),(.0180,s*.0290,.006),(-.0300,s*.0230,.006),(-.0300,s*.0080,.006)],[(.0150,s*.0100,.0200),(.0150,s*.0280,.0190),(-.0320,s*.0150,.0150),(-.0320,s*.0080,.0180)],'p_yellow');bx(.0168,s*.0130,.0085,.0188,s*.0265,.0170,'p_black')
        bx(-.0180,s*.0215,.0100,.0080,s*.0282,.0120,'p_green',.0003)
    bx(-.0600,-.0200,.0045,.0400,.0200,.0065,'p_black')
    body([(.0830,.0045,.0095),(.0600,.0075,.0145),(.0250,.0105,.0215),(.0080,.0110,.0225)],('p_yellow','p_green'),z0=.0065,cw=.003);bx(-.0140,-.0110,.0065,.0080,.0110,.0140,'p_yellow');sym(lambda g:bx(-.0140,g*.0085,.0140,.0080,g*.0112,.0225,'p_yellow'))
    body([(-.0140,.0110,.0330),(-.0300,.0085,.0290),(-.0640,.0050,.0165)],('p_yellow','p_green'),z0=.0065,cw=.003);driver(-.0050,0,.0140,'p_green','p_white');bx(-.0150,-.0038,.0310,-.0132,.0038,.0375,'p_black',.0008);bx(-.0260,-.0030,.0310,-.0140,.0030,.0372,'p_yellow',.0008)
    bx(.0760,-.0330,.0050,.0880,.0330,.0064,'p_yellow',.0004);bx(.0740,-.0320,.0078,.0790,.0320,.0088,'p_green',.0003);sym(lambda g:(bx(.0730,g*.0325,.0045,.0885,g*.0337,.0125,'p_yellow'),bx(-.0820,g*.0265,.0150,-.0660,g*.0280,.0400,'p_yellow')))
    hexa([(-.0660,-.0270,.0365),(-.0660,.0270,.0365),(-.0810,.0270,.0390),(-.0810,-.0270,.0390)],[(-.0660,-.0270,.0375),(-.0660,.0270,.0375),(-.0815,.0270,.0406),(-.0815,-.0270,.0406)],'p_green');bx(-.0780,-.0270,.0310,-.0690,.0270,.0320,'p_black');bx(-.0720,-.0012,.0140,-.0690,.0012,.0375,'p_black');bx(-.0700,-.0030,.0140,-.0660,.0030,.0180,'p_tail')
    [stud(x,0,z,'p_yellow') for x,z in ((.0660,.0132),(.0560,.0153),(.0460,.0173))]
def pink():
    f,r=.046,.045;R=.0118;base(f,r,R,R,'p_white')
    for s in (-1,1):
        for x in (f,-r): wheel(x,s*.0268,R,.0110,'p_white',7);arch(x,s,R,'p_pink',t=.0050)
    body([(.0750,.0195,.0140),(.0700,.0215,.0190),(.0300,.0215,.0225),(.0290,.0310,.0228),(.0120,.0312,.0232)],('p_pink','p_white'));body([(-.0250,.0312,.0235),(-.0290,.0312,.0240),(-.0295,.0215,.0240),(-.0720,.0205,.0215)],('p_pink','p_white'))
    bx(-.0250,-.0265,.0085,.0120,.0265,.0110,'p_navy');sym(lambda g:(bx(-.0250,g*.0262,.0085,.0120,g*.0312,.0232,'p_pink'),bx(-.0165,g*.0030,.0110,-.0035,g*.0230,.0150,'p_navy',.001),bx(-.0220,g*.0035,.0110,-.0165,g*.0225,.0275,'p_navy',.001),ball((-.0310,g*.0130,.0245),.0068,'p_pink',12,sc=(2.0,1,.85)),ring(-.0235,g*.0130-.0008,g*.0130+.0008,.0240,.0062,.0078,'p_chrome',0,np.pi,14)))
    driver(-.0110,.0130,.0145,'p_white','p_pink');bx(.0060,-.0255,.0190,.0125,.0255,.0245,'p_navy',.001);ring(.0040,.0128,.0132,.0215,.0040,.0052,'p_black')
    hexa([(.0150,-.0265,.0232),(.0150,.0265,.0232),(.0138,.0265,.0232),(.0138,-.0265,.0232)],[(.0070,-.0225,.0335),(.0070,.0225,.0335),(.0060,.0225,.0335),(.0060,-.0225,.0335)],'p_glass');cyl((.0065,-.0228,.0338),(.0065,.0228,.0338),.0010,'p_chrome',n=8);sym(lambda g:cyl((.0145,g*.0268,.0230),(.0065,g*.0228,.0338),.0010,'p_chrome',n=8))
    sym(lambda g:(bx(.0660,g*.0130,.0085,.0740,g*.0300,.0180,'p_pink',.001),ball((.0722,g*.0225,.0165),.0052,'p_cream',12,sc=(.8,1,1)),bx(-.0750,g*.0130,.0085,-.0690,g*.0300,.0205,'p_pink',.001),ball((-.0745,g*.0240,.0155),.0036,'p_tail',10,sc=(.6,1,1)),ball((-.0745,g*.0165,.0155),.0026,'p_amber',10,sc=(.6,1,1)),mirror(.0110,g*.0325,.0255,'p_chrome')))
    bx(.0725,-.0120,.0080,.0765,.0120,.0130,'p_black',.0008);bx(.0740,-.0300,.0055,.0775,.0300,.0078,'p_white',.001);bx(-.0780,-.0300,.0055,-.0740,.0300,.0080,'p_white',.001)
    [stud(x,s,z,'p_pink') for x,z in ((.0560,.0203),(-.0580,.0227)) for s in (-.0165,-.0105,.0105,.0165)];bx(-.0745,-.0230,.0225,-.0670,.0230,.0245,'p_pink',.0008)
def white():
    f,r=.049,.044;R=.0120;base(f,r,R,R)
    for s in (-1,1): wheel(f,s*.0268,R,.0105,'p_red',5);wheel(-r,s*.0268,R,.0120,'p_red',5);arch(f,s,R,'p_white');arch(-r,s,R,'p_white',w=.012,t=.0052)
    body([(.0800,.0140,.0115),(.0720,.0200,.0165),(.0330,.0215,.0232),(.0320,.0310,.0232),(.0050,.0312,.0238),(-.0270,.0312,.0250),(-.0280,.0215,.0258),(-.0600,.0210,.0262),(-.0745,.0205,.0225)],('p_white','p_navy'))
    cabin(.0060,-.0480,-.0060,-.0220,.0242,.0385,.0250,.0190,'p_white','p_white','p_navy')
    sym(lambda g:(hexa([(.0620,g*.0205,.009),(.0620,g*.0310,.009),(.0765,g*.0255,.009),(.0765,g*.0140,.009)],[(.0620,g*.0205,.0205),(.0620,g*.0310,.0200),(.0755,g*.0255,.0140),(.0755,g*.0140,.0145)],'p_white'),hexa([(.0650,g*.0215,.0186),(.0650,g*.0275,.0184),(.0745,g*.0240,.0142),(.0745,g*.0200,.0146)],[(.0650,g*.0215,.0200),(.0650,g*.0275,.0198),(.0750,g*.0240,.0156),(.0750,g*.0200,.0160)],'p_cream'),mirror(.0040,g*.0325,.0262,'p_navy')))
    for i in range(4): sym(lambda g:bx(.0290-i*.0042,g*.0308,.0130,.0268-i*.0042,g*.0318,.0215,'p_navy',.0002))
    bx(.0720,-.0300,.0045,.0815,.0300,.0062,'p_navy');bx(.0775,-.0100,.0070,.0800,.0100,.0105,'p_black');bx(-.0780,-.0295,.0085,-.0730,.0295,.0215,'p_white',.001);bx(-.0790,-.0275,.0140,-.0778,.0275,.0175,'p_tail');bx(-.0800,-.0290,.0050,-.0740,.0290,.0090,'p_navy')
    hexa([(-.0640,-.0295,.0245),(-.0640,.0295,.0245),(-.0820,.0295,.0285),(-.0820,-.0295,.0285)],[(-.0640,-.0295,.0258),(-.0640,.0295,.0258),(-.0825,.0295,.0312),(-.0825,-.0295,.0312)],'p_navy');hexa([(-.0080,-.0060,.0400),(-.0080,.0060,.0400),(-.0230,.0060,.0400),(-.0230,-.0060,.0400)],[(-.0090,-.0055,.0440),(-.0090,.0055,.0440),(-.0230,.0050,.0405),(-.0230,-.0050,.0405)],'p_white');bx(-.0082,-.0045,.0408,-.0074,.0045,.0432,'p_black',.0002)
    sym(lambda g:[cyl((-.0770,g*(.0040+i*.0050),.0072),(-.0815,g*(.0040+i*.0050),.0072),.0018,'p_chrome',n=10) for i in (0,1)]);[stud(x,s,z,'p_white') for x,z in ((.0560,.0193),(.0430,.0215),(-.0560,.0261)) for s in (-.0165,-.0105,.0105,.0165)]

# ================= second pass: finer parts, shared by every car =================
NUM={'grey':7,'blue':4,'orange':12,'yellow':3,'pink':9,'white':26}
def rev(x,s,z,prof,m,sg=1,n=36,smooth=True):
    # turned around the axle; prof is (radius, distance outwards)
    pr=np.array(prof,float);a=np.linspace(0,2*np.pi,n,endpoint=False);c,si=np.cos(a),np.sin(a)
    def st(p,nn):
        P=np.stack([x+p[:,0,None]*c,np.repeat(s+sg*p[:,1,None],n,1),z+p[:,0,None]*si],-1);N=np.stack([nn[:,0,None]*c,np.repeat(sg*nn[:,1,None],n,1),nn[:,0,None]*si],-1);I=np.arange(len(p)*n).reshape(-1,n);A=np.hstack([I,I[:,:1]]);q=np.stack([A[:-1,:-1],A[1:,:-1],A[1:,1:],A[:-1,1:]],-1).reshape(-1,4)
        add(m,P.reshape(-1,3),N.reshape(-1,3),np.vstack([q[:,:3],q[:,[0,2,3]]]),None,False)
    if smooth: d=np.gradient(pr,axis=0);st(pr,np.stack([d[:,1],-d[:,0]],-1))
    else:
        for p,q in zip(pr[:-1],pr[1:]): d=q-p;st(np.array([p,q]),np.tile([d[1],-d[0]],(2,1)))
def wheel_(x,s,r,w,rim,sp):
    sg=np.sign(s);h=w/2;R=lambda q:np.array([[np.cos(q),0,-np.sin(q)],[0,1,0],[np.sin(q),0,np.cos(q)]])
    # tyre: rounded shoulders, a raised band on the wall, staggered tread blocks
    rev(x,s,r,[(r*.70,-h),(r*.86,-h),(r*.95,-h+.0006),(r*.985,-h+.0018),(r*.985,h-.0018),(r*.95,h-.0004),(r*.90,h+.0002),(r*.84,h+.0003),(r*.76,h),(r*.71,h-.0008)],'p_tyre',sg,40)
    rev(x,s,r,[(r*.885,h+.0001),(r*.885,h+.0006),(r*.845,h+.0006),(r*.845,h+.0001)],'p_tyre',sg,40,False)
    for i in range(22):
        for lo,hi,o in ((.05,.33,0),(.37,.63,.5),(.67,.95,0)):
            q=(i+o)*2*np.pi/22;a=s-sg*h;b=s+sg*h;box(x-.0011,a+(b-a)*lo,2*r-.0009,x+.0011,a+(b-a)*hi,2*r+.0001,'p_tyre',.0003,R=R(q),c=(x,0,r))
    # rim: polished lip, deep barrel, brake disc, spokes, hub and bolts
    rev(x,s,r,[(r*.725,h-.0009),(r*.725,h+.0002),(r*.69,h+.0002),(r*.655,h-.0008),(r*.64,h-.0036)],'p_chrome' if rim!='p_dgrey' else 'p_rim',sg,40);rev(x,s,r,[(r*.66,h-.0044),(0,h-.0044)],'p_black',sg,28)
    rev(x,s,r,[(r*.50,h-.0040),(r*.50,h-.0034),(r*.20,h-.0034)],'p_rim',sg,28,False);cal=R(.9);bx_=(x-.0022,s+sg*(h-.0042),r+r*.36,x+.0022,s+sg*(h-.0026),r+r*.58);box(*bx_,'p_red',.0003,R=cal,c=(x,0,r))
    for i in range(sp):
        t=i*2*np.pi/sp;wd=.0019 if sp<8 else .0009
        box(x-wd,s+sg*(h-.0030),r+r*.12,x+wd,s+sg*(h-.0010),r+r*.665,rim,.00035,R=R(t),c=(x,0,r))
    rev(x,s,r,[(r*.27,h-.0030),(r*.27,h-.0008),(r*.20,h-.0002),(r*.12,h+.0003),(0,h+.0004)],rim,sg,20);rev(x,s,r,[(r*.105,h),(r*.105,h+.0010),(r*.07,h+.0013),(0,h+.0013)],'p_chrome',sg,12)
    for i in range(5): q=i*2*np.pi/5+.3;X,Z=x+r*.195*np.cos(q),r+r*.195*np.sin(q);cyl((X,s+sg*(h-.0006),Z),(X,s+sg*(h+.0004),Z),.00045,'p_chrome',n=6)
def arch(x,sg,r,m,w=.0105,y=.0325,t=.0042):
    a0=np.linspace(-.12,np.pi+.12,6)
    for a,b in zip(a0[:-1],a0[1:]): ring(x,sg*(y-w),sg*y,r,r+.0012,r+.0012+t,m,a+.012,b-.012,10)
    ring(x,sg*y,sg*(y+.0008),r,r+.0014,r+.0024,'p_black',-.12,np.pi+.12,36)
def body(st,cols,z0=.0085,seam=.00012,cw=.007):
    # two courses of brick on the flanks with staggered joints, tiles on top, a stripe down the middle
    X=np.array([q[0] for q in st]);o=np.argsort(X);W=lambda x:np.interp(x,X[o],np.array([q[1] for q in st])[o]);Z=lambda x:np.interp(x,X[o],np.array([q[2] for q in st])[o])
    for (xa,wa,za),(xb,wb,zb) in zip(st[:-1],st[1:]):
        L=abs(xa-xb);k=max(1,round(L/.0150));zm=lambda f:z0+(za+(zb-za)*f-z0)*.52
        for lay in (0,1):
            t=np.linspace(0,1,k+1)
            if lay==0 and k>1: t=np.r_[0,(t[:-1]+t[1:])/2,1]
            for f,g in zip(t[:-1],t[1:]):
                p,q=xa+(xb-xa)*f-seam,xa+(xb-xa)*g+seam;w1,w2=wa+(wb-wa)*f,wa+(wb-wa)*g;h1,h2=za+(zb-za)*f,za+(zb-za)*g
                lo1,hi1=(z0,zm(f)-.00012) if lay==0 else (zm(f)+.00012,h1);lo2,hi2=(z0,zm(g)-.00012) if lay==0 else (zm(g)+.00012,h2)
                for (u,v,u2,v2),m in zip(((-w1,-cw,-w2,-cw),(-cw,cw,-cw,cw),(cw,w1,cw,w2)),(cols[0],cols[1],cols[0])):
                    if lay==0 and u==-cw: continue
                    e=.0001;hexa([(p,u+e,lo1),(p,v-e,lo1),(q,v2-e,lo2),(q,u2+e,lo2)],[(p,u+e,hi1),(p,v-e,hi1),(q,v2-e,hi2),(q,u2+e,hi2)],m)
SEG={0:'abcdef',1:'bc',2:'abged',3:'abgcd',4:'fgbc',5:'afgcd',6:'afgedc',7:'abc',8:'abcdefg',9:'abcdfg'}
def digits(c,rt,up,nr,h,num,m='p_black'):
    c,rt,up,nr=[np.array(q,float) for q in (c,rt,up,nr)];ds=[int(q) for q in str(num)];w=h*.52;t=h*.17;tot=len(ds)*w+(len(ds)-1)*t*1.1
    def bar(a,b,wd): d=b-a;d=d/np.linalg.norm(d);sd=np.cross(d,nr);q=[a-sd*wd/2-d*wd*.42,a+sd*wd/2-d*wd*.42,b+sd*wd/2+d*wd*.42,b-sd*wd/2+d*wd*.42];hexa([p for p in q],[p+nr*.0003 for p in q],m)
    for i,d in enumerate(ds):
        o=c+rt*(-tot/2+w/2+i*(w+t*1.1));P=lambda u,v:o+rt*u*(w-t)/2+up*v*(h-t)/2
        E={'a':(P(-1,1),P(1,1)),'b':(P(1,1),P(1,0)),'c':(P(1,0),P(1,-1)),'d':(P(-1,-1),P(1,-1)),'e':(P(-1,0),P(-1,-1)),'f':(P(-1,1),P(-1,0)),'g':(P(-1,0),P(1,0))}
        for k in SEG[d]: bar(*E[k],t)
def roundel(c,rt,up,nr,r,num):
    c,nr=np.array(c,float),np.array(nr,float);cyl(c,c+nr*.00035,r+.0006,'p_black',n=28);cyl(c+nr*.0002,c+nr*.0006,r,'p_white',n=28);digits(c+nr*.0006,rt,up,nr,r*1.12,num)
def side_num(x,z,n,r=.0062,y=.0313): sym(lambda g:roundel((x,g*y,z),(g,0,0),(0,0,1),(0,g,0),r,NUM[n]))
def top_num(x,z,n,r=.0085,dz=0): u=np.array([1,0,dz])/np.hypot(1,dz);roundel((x,0,z),(0,1,0),u,(-u[2],0,u[0]),r,NUM[n])
def plate(x,z,n): bx(x-.0004,-.0085,z-.0028,x+.0002,.0085,z+.0028,'p_black',.0002);bx(x-.0008,-.0079,z-.0023,x,.0079,z+.0023,'p_white',.0001);digits((x-.0008,0,z),(0,1,0),(0,0,1),(-1,0,0),.0032,NUM[n])
def hose(P,r,m,n=7,k=5):
    P=np.array(P,float);Q=np.vstack([2*P[0]-P[1],P,2*P[-1]-P[-2]]);o=[]
    for i in range(1,len(Q)-2):
        for t in np.linspace(0,1,k,endpoint=False): a,b,c,d=Q[i-1:i+3];o.append(.5*(2*b+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
    o.append(P[-1])
    for a,b in zip(o[:-1],o[1:]): cyl(a,b+(b-a)*.12,r,m,n=n,cap=False)
def lamp(x,s,z,r,m,rim='p_black',back=False):
    g=-1 if back else 1;C=lambda a,b,ra,rb,mm,n=22: cyl((x+g*a,s,z),(x+g*b,s,z),ra,mm,rb,n=n)
    C(-.002,.0005,r+.0011,r+.0010,rim);C(.0003,.0009,r*1.02,r*.98,'p_chrome');C(.0008,.0014,r*.90,r*.80,m)
    for i in (-1,0,1): bx(x+g*.0013,s+i*r*.42-.00016,z-r*.66,x+g*.00165,s+i*r*.42+.00016,z+r*.66,rim,.0001)
def cabin(xf,xr,rf,rr,zb,zt,w0,w1,roof,pil,stripe=None,suit='p_red',hel='p_white'):
    b=[(xf,-w0,zb),(xf,w0,zb),(xr,w0,zb),(xr,-w0,zb)];t=[(rf,-w1,zt),(rf,w1,zt),(rr,w1,zt),(rr,-w1,zt)];hexa(b,t,'p_glass')
    k=max(2,round((rf-rr)/.0085))
    for i in range(k):
        a,c=rr-.0006+(rf-rr+.0012)*i/k,rr-.0006+(rf-rr+.0012)*(i+1)/k
        for u,v,m in ((-w1-.0006,-.0071,roof),(-.0069,.0069,stripe or roof),(.0071,w1+.0006,roof)): bx(a+.0001,u,zt-.0004,c-.0001,v,zt+.0019,m,.0003)
    for p,q in zip(b,t): p,q=np.array(p),np.array(q);cyl(p,q,.0015,pil,n=8)
    for p,q in ((0,1),(2,3)): cyl(np.array(b[p]),np.array(b[q]),.0010,'p_black',n=6);cyl(np.array(t[p]),np.array(t[q]),.0009,'p_black',n=6)
    md=((xf+xr)/2-.002,(rf+rr)/2-.002);sym(lambda g:(cyl((md[0],g*w0,zb),(md[1],g*w1,zt),.0013,pil,n=7),cyl((xf,g*w0,zb),(xr,g*w0,zb),.0010,'p_black',n=6),cyl((rf,g*w1,zt),(rr,g*w1,zt),.0009,'p_black',n=6)))
    # inside: dark tub, dash, two seats, wheel, cage and a driver
    L=xf-xr;ht=zt-zb;bx(xr+L*.06,-w0+.0025,zb-.0002,xf-L*.05,w0-.0025,zb+.0003,'p_black',.0001);bx(xf-L*.26,-w0*.80,zb,xf-L*.18,w0*.80,zb+ht*.20,'p_dgrey',.0006)
    sx=md[0]-.003
    for g in (-1,1): bx(sx-.0085,g*.0100-.0052,zb,sx-.0055,g*.0100+.0052,zb+ht*.62,suit if g<0 else 'p_dgrey',.0009);bx(sx-.0060,g*.0100-.0052,zb,sx+.0030,g*.0100+.0052,zb+ht*.10,'p_dgrey',.0004)
    hz=zb+ht*.56;bx(sx-.0052,.0052,zb,sx+.0002,.0148,zb+ht*.38,suit,.0010);ball((sx-.0018,.0100,hz),.0047,hel,12,sc=(1.05,.95,1));ring(sx-.0018,.0100-.0040,.0100+.0040,hz+.0002,.0040,.0051,'p_black',-.42,.42,8)
    rg=xf-L*.31;ring(rg,.0098,.0102,zb+ht*.30,.0022,.0030,'p_black',0,2*np.pi,16)
    for g in (-1,1): cyl((sx-.0100,g*w1*.86,zb),(sx-.0100,g*w1*.80,zt-.0008),.0008,'p_rim',n=6);
    cyl((sx-.0100,-w1*.80,zt-.0010),(sx-.0100,w1*.80,zt-.0010),.0008,'p_rim',n=6);cyl((sx-.0100,-w1*.8,zb+.001),(sx-.0100,w1*.8,zt-.0015),.0007,'p_rim',n=6)
def mirror(x,s,z,m): sg=np.sign(s);cyl((x,s-sg*.0045,z-.0022),(x,s,z+.0008),.0007,'p_black',n=6);bx(x-.0012,s-.0030,z-.0008,x+.0026,s+.0030,z+.0034,m,.0009);bx(x-.0015,s-.0025,z-.0003,x-.0011,s+.0025,z+.0029,'p_chrome',.0001)
def grille(x,s0,s1,z0,z1,m='p_chrome',nz=5,ny=0,d=.0008):
    bx(x-.002,s0,z0,x,s1,z1,'p_black',.0002)
    for i in range(nz): q=z0+(z1-z0)*(i+.5)/nz;bx(x-.0002,s0+.0004,q-(z1-z0)/nz*.22,x+d,s1-.0004,q+(z1-z0)/nz*.22,m,.0001)
    for i in range(ny): q=s0+(s1-s0)*(i+.5)/ny;bx(x-.0002,q-.0003,z0+.0003,x+d*1.2,q+.0003,z1-.0003,m,.0001)
def vents(x0,x1,z0,z1,n,m='p_black',y=.0313):
    for i in range(n): a=x0+(x1-x0)*(i+.5)/n;d=abs(x1-x0)/n*.28;sym(lambda g:hexa([(a-d,g*(y-.001),z0),(a+d,g*(y-.001),z0),(a+d,g*(y+.0004),z0),(a-d,g*(y+.0004),z0)],[(a-d-.0012,g*(y-.001),z1),(a+d-.0012,g*(y-.001),z1),(a+d-.0012,g*(y+.0004),z1),(a-d-.0012,g*(y+.0004),z1)],m))
def doors(x0,x1,z0,z1,y=.0312):
    for g in (-1,1):
        for x in (x0,x1): bx(x-.00022,g*(y-.0006),z0,x+.00022,g*(y+.00018),z1,'p_black',0)
        bx(x0,g*(y-.0006),z0-.0002,x1,g*(y+.00018),z0+.0002,'p_black',0);h=min(x0,x1)+.0032;bx(h-.0004,g*(y-.0004),z1-.0042,h+.0040,g*(y+.0012),z1-.0030,'p_chrome',.0004)
def diffuser(x,z0,z1,w=.024,n=7,m='p_dgrey'):
    bx(x,-w-.003,z1-.0008,x+.010,w+.003,z1,'p_black',.0002)
    for s in np.linspace(-w,w,n): bx(x-.0008,s-.00045,z0,x+.010,s+.00045,z1,m,.0001)
def pipe(x,s,z,r,L=.007): cyl((x+L,s,z),(x,s,z),r,'p_chrome',n=18);cyl((x+.0002,s,z),(x-.0001,s,z),r*.74,'p_black',n=16);rev_=None
def studs(xs,ss,z,m): [stud(x,s,z(x) if callable(z) else z,m) for x in xs for s in ss]
def hook(x,z,s=.0205,g=1): ring(x,s-.0005,s+.0005,z,.0014,.0024,'p_red',0,2*np.pi,14)
def grey():
    # an original: a chunky street rod with its engine out in the open
    f,r=.047,.047;base(f,r,.0115,.0134,'p_dgrey');rf,rr=.0115,.0134
    for s in (-1,1): wheel(f,s*.0268,rf,.0105,'p_rim',5);wheel(-r,s*.0272,rr,.0138,'p_rim',5);arch(f,s,rf,'p_mgrey');arch(-r,s,rr,'p_mgrey',w=.0125)
    body([(.0765,.019,.0165),(.0725,.0215,.021),(.0330,.0215,.0242),(.0300,.031,.0246),(.0150,.0312,.0250)],('p_mgrey','p_red'))
    body([(.0150,.0312,.0250),(-.0150,.0312,.0250),(-.0290,.0312,.0256)],('p_mgrey','p_red'));body([(-.0290,.0215,.0256),(-.0640,.0215,.0246),(-.0740,.0215,.0232)],('p_mgrey','p_red'))
    cabin(.0170,-.0400,.0035,-.0200,.0250,.0405,.0262,.0215,'p_mgrey','p_mgrey','p_red','p_red','p_cream');doors(.0125,-.0165,.0100,.0246);side_num(-.0020,.0172,'grey');top_num(-.0085,.0424,'grey',.0072)
    grille(.0778,-.0122,.0122,.0094,.0164,'p_chrome',6,1)
    sym(lambda g:(bx(.0700,g*.0125,.0090,.0768,g*.0300,.0205,'p_mgrey',.0008),lamp(.0770,g*.0185,.0150,.0037,'p_cream','p_chrome'),lamp(.0770,g*.0263,.0150,.0026,'p_amber','p_chrome'),bx(.0702,g*.0140,.0205,.0762,g*.0290,.0212,'p_dgrey',.0002)))
    bx(.0765,-.0310,.0060,.0802,.0310,.0088,'p_chrome',.0010);sym(lambda g:bx(.0795,g*.0100,.0050,.0815,g*.0135,.0100,'p_chrome',.0007));hook(.0812,.0060)
    # engine: block, ribbed covers, eight trumpets, headers, belt and hoses
    bx(.0325,-.0098,.0235,.0590,.0098,.0268,'p_black',.0005);bx(.0350,-.0070,.0265,.0560,.0070,.0300,'p_dgrey',.0008)
    for g in (-1,1):
        hexa([(.0355,g*.0050,.0290),(.0355,g*.0105,.0262),(.0555,g*.0105,.0262),(.0555,g*.0050,.0290)],[(.0360,g*.0058,.0312),(.0360,g*.0112,.0284),(.0550,g*.0112,.0284),(.0550,g*.0058,.0312)],'p_red')
        for i in range(5): x=.0375+i*.0040;cyl((x,g*.0062,.0315),(x,g*.0112,.0288),.0005,'p_chrome',n=5)
        for i in range(4): x=.0372+i*.0046;hose([(x,g*.0100,.0262),(x-.0008,g*.0170,.0268),(x-.0022,g*.0225,.0245),(x-.0040,g*.0250,.0190)],.0013,'p_chrome',8,4)
        for i in range(4): x=.0378+i*.0046;lathe(x,g*.0026,[(.0013,.0298),(.0013,.0338),(.0016,.0352),(.0024,.0364),(.0020,.0366),(.0010,.0340),(0,.0335)],'p_chrome',14)
    for s,z,r in ((0,.0282,.0030),(.0052,.0262,.0020),(-.0052,.0262,.0020)): cyl((.0585,s,z),(.0600,s,z),r,'p_rim',n=16);cyl((.0598,s,z),(.0604,s,z),r*.4,'p_chrome',n=10)
    hose([(.0560,.0040,.0300),(.0620,.0070,.0305),(.0660,.0110,.0265),(.0665,.0130,.0215)],.0010,'p_black');hose([(.0340,-.0060,.0290),(.0290,-.0110,.0300),(.0235,-.0140,.0275),(.0215,-.0150,.0245)],.0010,'p_red');hose([(.0350,.0070,.0285),(.0300,.0120,.0290),(.0250,.0150,.0265),(.0225,.0165,.0245)],.0008,'p_black')
    # side pipes with heat shields, step and fuel can
    for g in (-1,1):
        for o,z in ((.0338,.0080),(.0330,.0115)): cyl((.0335,g*o,z),(-.0300,g*o,z),.0017,'p_chrome',n=14);cyl((-.0300,g*o,z),(-.0325,g*(o+.0010),z),.0020,'p_black',n=14)
        for i in range(9): x=.0270-i*.0062;bx(x-.0010,g*.0322,.0066,x+.0010,g*.0358,.0131,'p_rim',.0003)
        mirror(.0130,g*.0330,.0272,'p_mgrey')
    # tail: ducktail, lamps in bezels, boot rack with a tool case and a fuel can
    bx(-.0785,-.0300,.0085,-.0735,.0300,.0190,'p_mgrey',.0008);hexa([(-.0660,-.0300,.0245),(-.0660,.0300,.0245),(-.0800,.0300,.0285),(-.0800,-.0300,.0285)],[(-.0660,-.0300,.0256),(-.0660,.0300,.0256),(-.0805,.0300,.0310),(-.0805,-.0300,.0310)],'p_red');sym(lambda g:bx(-.0815,g*.0292,.0215,-.0665,g*.0306,.0322,'p_mgrey',.0005))
    for i in (-.0250,-.0175,.0175,.0250): lamp(-.0784,i,.0140,.0027,'p_tail','p_chrome',True)
    plate(-.0790,.0150,'grey');bx(-.0808,-.0310,.0058,-.0770,.0310,.0086,'p_chrome',.001);sym(lambda g:pipe(-.0830,g*.0105,.0062,.0026,.010));diffuser(-.0785,.0040,.0072,.020,5)
    for x in (-.0465,-.0615): cyl((x,-.0165,.0285),(x,.0165,.0285),.0008,'p_chrome',n=8)
    sym(lambda g:(cyl((-.0445,g*.0165,.0285),(-.0635,g*.0165,.0285),.0008,'p_chrome',n=8),[cyl((x,g*.0165,.0248),(x,g*.0165,.0285),.0007,'p_chrome',n=7) for x in (-.0465,-.0615)]))
    bx(-.0610,-.0140,.0290,-.0470,.0010,.0345,'p_dgrey',.0010);bx(-.0612,-.0095,.0345,-.0468,-.0035,.0350,'p_black',.0002);bx(-.0565,-.0085,.0350,-.0515,-.0045,.0362,'p_chrome',.0004);bx(-.0600,.0035,.0290,-.0480,.0135,.0375,'p_red',.0012);cyl((-.0570,.0085,.0375),(-.0570,.0085,.0390),.0014,'p_yellow',n=12);bx(-.0530,.0070,.0375,-.0490,.0100,.0388,'p_red',.0004)
    studs((.0660,.0650),(-.0170,-.0095,.0095,.0170),.0214,'p_mgrey');studs((-.0705,),(-.0125,.0125),.0244,'p_mgrey');vents(.0285,.0190,.0150,.0215,3)
    cyl((-.0360,.0190,.0250),(-.0420,.0190,.0560),.0004,'p_black',n=6);ball((-.0420,.0190,.0560),.0011,'p_red',8)
CARS=[('grey',grey),('blue',blue),('orange',orange),('yellow',yellow),('pink',pink),('white',white)]
def extras(n):
    F={'grey':(.0170,.0035,.0250,.0405),'blue':(.0230,.0060,.0205,.0345),'orange':(.0230,.0110,.0290,.0475),'white':(.0060,-.0060,.0242,.0385)}
    if n in F:
        xf,rf,zb,zt=F[n]
        for s0,s1 in ((-.013,.001),(.002,.016)): cyl((xf+.0006,s0,zb+.0008),(xf+(rf-xf)*.55+.0012,s1,zb+(zt-zb)*.55+.0006),.00040,'p_black',n=6);cyl((xf+.0010,s0,zb),(xf+.0010,s0,zb+.0016),.0008,'p_dgrey',n=8)
    if n=='blue':
        doors(.0135,-.0130,.0095,.0185);side_num(.0005,.0140,n,.0052);top_num(.0465,.0207,n,.0085,-.19);vents(-.0165,-.0270,.0110,.0180,4);plate(-.0762,.0100,n);diffuser(-.0800,.0035,.0085);sym(lambda g:(pipe(-.0800,g*.0065,.0160,.0024),hexa([(-.0300,g*.0225,.0215),(-.0300,g*.0300,.0215),(-.0390,g*.0300,.0215),(-.0390,g*.0225,.0215)],[(-.0300,g*.0235,.0255),(-.0300,g*.0295,.0255),(-.0385,g*.0290,.0222),(-.0385,g*.0235,.0222)],'p_white'),bx(-.0302,g*.0242,.0222,-.0296,g*.0288,.0250,'p_black',.0001),cyl((-.0745,g*.0230,.0150),(-.0772,g*.0230,.0150),.0021,'p_tail',n=14),lamp(.0738,g*.0232,.0136,.0017,'p_cream'),lamp(.0738,g*.0278,.0136,.0017,'p_cream')))
        for i in range(5): bx(-.0400-i*.0058,-.0120,.0226-i*.0003,-.0370-i*.0058,.0120,.0236-i*.0003,'p_dgrey',.0003)
        bx(-.0874,-.0300,.0402,-.0862,.0300,.0425,'p_white',.0002)
    if n=='orange':
        doors(.0150,-.0180,.0135,.0282);side_num(-.0020,.0212,n,.0066);top_num(.0470,.0277,n,.0082,-.09);plate(-.0694,.0215,n);bx(-.0700,-.0125,.0085,-.0640,.0125,.0245,'p_dgrey',.0008) if 0 else None
        sym(lambda g:(lamp(-.0662,g*.0258,.0255,.0024,'p_tail','p_black',True),lamp(-.0662,g*.0258,.0195,.0024,'p_amber','p_black',True),pipe(-.0735,g*.0180,.0095,.0022),cyl((.0235,g*.0322,.0100),(-.0235,g*.0322,.0100),.0018,'p_dgrey',n=12),bx(.0170,g*.0300,.0290,.0290,g*.0318,.0305,'p_black',.0003)))
        # bull bar, snorkel, roof load
        for z in (.0125,.0215): cyl((.0745,-.0220,z),(.0745,.0220,z),.0011,'p_rim',n=10)
        sym(lambda g:cyl((.0745,g*.0170,.0105),(.0735,g*.0170,.0245),.0011,'p_rim',n=10));hose([(.0300,.0250,.0285),(.0270,.0285,.0330),(.0170,.0280,.0440),(.0140,.0275,.0520)],.0017,'p_black',10);cyl((.0140,.0275,.0510),(.0140,.0275,.0545),.0030,'p_black',n=14)
        bx(-.0480,.0045,.0500,-.0380,.0145,.0575,'p_red',.0010);bx(-.0480,-.0145,.0500,-.0380,-.0020,.0560,'p_dgrey',.0010);[cyl((x,-.0190,.0500),(x,.0190,.0500),.0007,'p_rim',n=6) for x in (-.0520,-.0360,-.0100)];hook(.0755,.0095)
        for x in (.0450,-.0450): sym(lambda g:bx(x-.0010,g*.0290,.0050,x+.0010,g*.0300,.0080,'p_rim',.0002))
    if n=='yellow':
        top_num(.0355,.0202,n,.0066,-.22);sym(lambda g:(roundel((-.0745,g*.0280,.0275),(g,0,0),(0,0,1),(0,g,0),.0060,NUM[n]),mirror(.0110,g*.0165,.0245,'p_yellow'),cyl((.0100,g*.0100,.0225),(.0108,g*.0140,.0245),.0005,'p_black',n=5),pipe(-.0720,g*.0062,.0120,.0019,.012),[bx(-.0010-i*.0050,g*.0120,.0188-i*.0006,.0015-i*.0050,g*.0250,.0196-i*.0006,'p_dgrey',.0002) for i in range(4)],bx(.0745,g*.0120,.0064,.0870,g*.0128,.0098,'p_green',.0002)))
        ring(.0080,-.0095,-.0085,.0225,.0,.0001,'p_black') if 0 else None;ring(.0035,-.0045,.0045,.0235,.0010,.0016,'p_black',0,2*np.pi,10);hose([(.0085,0,.0225),(.0050,0,.0305),(-.0060,.0085,.0320),(-.0130,.0095,.0325)],.0009,'p_black',8);hose([(.0050,0,.0305),(-.0060,-.0085,.0320),(-.0130,-.0095,.0325)],.0009,'p_black',8)
        diffuser(-.0700,.0040,.0100,.016,5);lamp(-.0705,0,.0160,.0024,'p_tail','p_black',True);studs((-.0400,-.0480),(0,),lambda x:.0290+(x+.0300)*.37,'p_yellow');cyl((.0700,0,.0125),(.0700,0,.0190),.0003,'p_black',n=5)
    if n=='pink':
        doors(.0110,-.0230,.0100,.0228);side_num(-.0065,.0160,n,.0060);top_num(.0480,.0212,n,.0080,-.09);plate(-.0752,.0140,n);grille(.0770,-.0118,.0118,.0082,.0130,'p_chrome',4,0)
        sym(lambda g:(pipe(-.0815,g*.0110,.0058,.0021),bx(.0290,g*.0314,.0135,-.0250,g*.0318,.0143,'p_chrome',.0001),lamp(.0762,g*.0225,.0150,.0036,'p_cream','p_chrome'),lamp(-.0752,g*.0245,.0150,.0028,'p_tail','p_chrome',True),lamp(-.0752,g*.0180,.0150,.0019,'p_amber','p_chrome',True)))
        bx(.0100,-.0060,.0215,.0118,-.0010,.0245,'p_chrome',.0002);[cyl((-.0640,s,.0236),(-.0560,s,.0244),.0006,'p_chrome',n=7) for s in np.linspace(-.012,.012,5)];bx(-.0230,-.0210,.0276,-.0190,-.0050,.0282,'p_white',.0004);cyl((.0045,.0130,.0215),(.0110,.0130,.0190),.0006,'p_black',n=6)
        hexa([(.0700,-.0030,.0190),(.0700,.0030,.0190),(.0655,.0030,.0195),(.0655,-.0030,.0195)],[(.0695,-.0008,.0215),(.0695,.0008,.0215),(.0655,.0008,.0225),(.0655,-.0008,.0225)],'p_chrome')
    if n=='white':
        doors(.0040,-.0200,.0098,.0238);side_num(-.0100,.0170,n,.0062);top_num(.0470,.0208,n,.0088,-.17);plate(-.0795,.0118,n);diffuser(-.0810,.0032,.0070);grille(.0806,-.0100,.0100,.0070,.0108,'p_rim',4,0)
        sym(lambda g:(lamp(-.0788,g*.0215,.0157,.0028,'p_tail','p_black',True),lamp(-.0788,g*.0140,.0157,.0028,'p_tail','p_black',True),bx(.0480,g*.0050,.0216,.0400,g*.0110,.0224,'p_black',.0002),cyl((-.0680,g*.0200,.0225),(-.0720,g*.0200,.0275),.0010,'p_dgrey',n=8),bx(.0700,g*.0290,.0045,.0815,g*.0306,.0105,'p_navy',.0004)))
        for i in range(4): bx(-.0490-i*.0035,-.0130,.0262-i*.0001,-.0470-i*.0035,.0130,.0270-i*.0001,'p_black',.0002)
    if n in('orange','white'): cyl((-.030,.017,zt),(-.036,.017,zt+.018),.0003,'p_black',n=5)
def all_cars():
    out={}
    for n,f in CARS: geo.OUT.clear();CUR[0]=n;WH[n]=[];f();extras(n);out[n]={k[0]:v for k,v in geo.OUT.items()}
    geo.OUT.clear();return out
