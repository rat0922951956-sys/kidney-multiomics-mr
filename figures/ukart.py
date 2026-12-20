"""Original editable paths for the kidney multi-omics illustrations.
icon(ax, name, x, y, size) uses data coordinates in print points, with y down.
Run directly to export the twelve transparent icons and the proof sheet.
All drawings are diagrammatic. Colour and spatial dimensions are not data.
"""
import math
from pathlib import Path
from matplotlib.patches import PathPatch, Ellipse
from matplotlib.path import Path as MPath
from matplotlib.transforms import Affine2D
import numpy as np

def polar(cx,cy,r,a):
    a=math.radians(a)
    return cx+r*math.cos(a),cy+r*math.sin(a)

class Art:
    def __init__(self,ax,x,y,size):
        self.ax=ax
        self.s=size/100
        self.tr=Affine2D().scale(self.s).translate(x-size/2,y-size/2)+ax.transData
    def add(self,p):
        p.set_transform(self.tr)
        self.ax.add_patch(p)
    def path(self,xy,c,k='none',lw=1.1,curve=True):
        if isinstance(xy,str):
            xy=np.array([float(j) for j in xy.split()]).reshape(-1,2)
        if curve and (len(xy)-1)%3:raise ValueError('Cubic control points required')
        codes=[MPath.MOVETO]+[MPath.CURVE4 if curve else MPath.LINETO]*(len(xy)-1)
        if c!='none':
            xy=np.vstack((xy,xy[0]))
            codes.append(MPath.CLOSEPOLY)
        self.add(PathPatch(MPath(xy,codes),facecolor=c,edgecolor=k,lw=lw*self.s,joinstyle='round',capstyle='round',zorder=2.5))
    def line(self,xy,k,lw=1.2):self.path(xy,'none',k,lw)
    def poly(self,xy,c,k='none',lw=1.2):self.path(xy,c,k,lw,False)
    def seg(self,xy,k,lw=1.2):self.poly(xy,'none',k,lw)
    def oval(self,x,y,a,b,c,k='none',lw=1,rot=0):
        self.add(Ellipse((x,y),2*a,2*b,angle=rot,edgecolor=k,facecolor=c,lw=lw*self.s,zorder=2.5))
    def dot(self,x,y,r,c,k='none',lw=1):self.oval(x,y,r,r,c,k,lw)
    def tube(self,pts,outer,inner,r,rim=1):
        self.line(pts,outer,r)
        self.line(pts,inner,r-2*rim)

def kidney(g):
    g.path('47 5 69 3 80 23 66 34 54 42 55 50 66 58 81 69 67 92 48 92 24 94 9 76 9 49 8 25 22 7 47 5','#BE5960','#923F48',1.6)
    g.path('47 9 67 7 74 23 64 30 51 39 51 52 63 61 76 71 64 88 47 88 26 89 13 72 13 49 12 27 24 12 47 9','#F5B899','#FFCFB0',1.2)
    g.path('48 19 57 17 67 25 58 32 44 45 52 58 58 66 66 74 56 81 46 78 26 71 23 59 25 42 28 27 34 22 48 19','#FFE2C1')
    g.tube('47 48 64 55 75 56 75 73 76 81 75 89 79 94','#A8784A','#FBD29C',7)
    g.path('45 27 43 41 38 40 33 42 26 44 28 49 34 49 43 48 46 50 44 59 43 72 48 71 49 63 50 56 53 56 61 59 70 60 66 52 57 48 47 44 46 38 50 29 51 25 48 23 45 27','#FFF0D1','#CD9863',1)
    for x1,y1,x2,y2,r in [(49,31,52,16,8),(39,34,31,21,8),(33,43,19,38,7),(34,52,19,56,7),(39,60,28,71,7),(51,66,50,81,9)]:
        a=np.array([x1,y1]);b=np.array([x2,y2]);u=(b-a)/np.linalg.norm(b-a);v=np.array([-u[1],u[0]])
        g.path([a+v*1.5,b+v*r*.91-u*5,b+v*r*1.3+u*2,b+u*2.6,b-v*r*1.28+u*2,b-v*r-u*4,a-1.5*v,a-1.65*v-u*2,a+v-u*2,a+v*1.5],'#BC6260','#A24D51',.85)
        for t in (-.56,-.17,.24,.62):g.seg([a+2*u+v*2*t,b+v*r*t],'#F19C83',.9)
    g.tube('92 34 72 34 65 44 43 44','#9E4640','#D75A4D',7.6)
    for l in ['48 44 41 39 43 36 37 29','46 44 38 41 35 45 29 43','49 44 45 56 38 54 36 61']:g.line(l,'#C95449',2.2)
    g.tube('93 49 72 46 66 51 43 48','#2D5880','#5591B8',8.3)
    for l in ['48 48 40 46 40 53 30 54','49 49 48 53 50 57 45 63']:g.line(l,'#417DAB',2)
    for x,y,r,c,k in [(92,34,3.7,'#9C413C','#F09276'),(93,49,4,'#235076','#A0CADD')]:g.oval(x,y,1.9,r,c,k,1.1)
    g.line('16 38 17 23 32 12 44 12','#FFE1BC',1.7)

def brain(g):
    # Lateral view, frontal lobe to the left, hindbrain and medulla below.
    g.path('50 64 55 74 63 78 62 91 66 93 69 92 72 90 68 83 67 74 73 66','#D49083','#8D514A',1.4)
    g.path('53 65 56 74 62 76 64 85 67 79 64 72 62 68','#F6BE99')
    g.path('60 67 62 86 77 85 82 81 90 78 91 67 84 60 76 53 64 56 60 67','#DC837B','#995258',1.5)
    for i in range(5):
        y=65+3.3*i
        g.line([(62+i,y),(71,y-3),(79,y-5),(86-i*.7,y+.2)],'#F7B79E',1.7)
    g.path('6 44 4 36 8 29 16 26 16 21 24 16 30 17 33 10 42 9 48 12 54 8 63 11 66 15 73 14 81 19 81 25 89 26 93 35 92 41 98 48 96 58 89 62 84 69 77 66 70 66 66 75 50 72 46 71 38 78 25 71 25 63 16 66 11 61 10 56 4 53 3 47 6 44','#F4B09F','#924650',1.7)
    g.path('10 56 16 60 24 57 29 61 32 66 38 69 48 66 55 67 64 68 68 61 81 63 90 60 95 52 96 64 83 69 70 66 65 73 52 72 46 71 37 77 26 71 25 63 18 65 13 61 10 56','#DA817B')
    gyri=['11 54 17 56 21 51 24 49 36 39 40 49 48 44 58 38 59 48 65 44','26 64 34 53 39 57 44 52 50 49 54 54 59 50','10 42 19 43 16 32 24 31 34 31 25 21 32 18','16 44 23 47 23 38 31 37 39 37 36 44 40 45','36 25 40 22 46 25 49 13','51 17 50 28 38 26 43 35 46 39 52 32 52 42','58 16 54 23 59 27 54 30 50 32 58 34 60 40','66 17 58 26 70 31 62 35','74 23 66 33 71 33 73 41 74 46 69 52 65 53','82 27 83 32 73 35 82 40 86 43 81 47 78 48','88 45 94 59 76 51 73 59','65 56 63 65 48 58 44 66','37 63 42 64 44 55 53 58','10 35 17 33 16 29 19 26','88 38 86 34 86 36 84 35']
    for s in gyri:
        p=np.array([float(i) for i in s.split()]).reshape(-1,2)
        g.line(p+[.6,-1.8],'#FFD6B7',2.3);g.line(s,'#AC5960',1.65)
    for s in ['33 18 37 13 41 12 45 14','9 49 10 45 13 48 15 47','24 25 28 21 23 19 20 25','61 13 56 11 53 14 52 14']:g.line(s,'#FFE1C9',2.3)

def tubule(g):
    g.dot(50,50,45,'#CFE7E2','#267E80',1.5)
    g.dot(50,50,42,'#FFF9E8','#6E998F',1.0)
    for i in range(11):
        a=i*360/11;d=180/11
        pp=lambda r,b:polar(50,50,r,a+b)
        ro=41.5;ri=22
        g.path([pp(ro,-d),pp(ro+1.8,-.32*d),pp(ro+1.8,.32*d),pp(ro,d),pp(32,d-3),pp(28,d+2),pp(ri,d),pp(ri-4,.32*d),pp(ri-4,-.32*d),pp(ri,-d),pp(28,-d+2),pp(32,-d-3),pp(ro,-d)],['#A4D7CA','#BCE0D0','#C6E6D9'][i%3],'#39877F',1)
        g.oval(*pp(34,0),5.1,5.8,'#406E93','#2E5B7B',.85,rot=a)
        g.oval(*pp(35,-1),3.4,3.8,'#5888A5',rot=a)
        g.dot(*pp(33,2.6),1.6,'#284F6C')
        for t in np.linspace(-d*.82,d*.82,7):g.seg([pp(20,t),pp(17.1+.7*math.sin(t),t)],'#A77F48',1.25)
        for t in [-10,10]:
            g.oval(*pp(28,t),3,1.24,'#EBA976','#BB7249',.6,rot=a+t)
        for t in [-5,2,8]:g.dot(*pp(24+.6*math.sin(t),t),.95,'#388D86')
    for z in [(43,46,2.4),(53,53,3),(48,59,1.4),(53,41,1.6),(60,48,1.25)]:g.dot(*z,'#E8C58D')

def lipid(g):
    g.dot(50,50,39,'#A5DCD2','#437D85',1.4)
    g.dot(47,48,35,'#CAE9DD')
    g.dot(49,50,28,'#F7DE9D','#BD8548',1.1)
    for i in range(11):
        a=360*i/11;x,y=polar(49,50,20,a)
        g.dot(x,y,5.8,'#EB9F49','#AD6A31',1)
        g.oval(x-1.2,y-1.7,3.3,2.3,'#FFD680',rot=-24)
    for i in range(5):
        x,y=polar(49,50,9.3,72*i+12)
        g.dot(x,y,5.7,'#E8874A','#AC6435',1)
        g.oval(x-1.3,y-1.6,3,2.4,'#FFBC6B',rot=-23)
    for j in range(29):
        a=j*360/29+4
        for k in [-1,1]:g.seg([polar(50,50,39,a+k*1.7),polar(50,50,34,a+k*3),polar(50,50,30,a+k*2.8)],'#418E8E',1.5)
        x,y=polar(50,50,40,a);g.dot(x,y,4,'#359D99','#186D70',1.1);g.dot(x-.9,y-1.1,2.15,'#83CEC0')
    for path in ['10 37 7 29 23 34 24 18 26 8 32 15 41 7','88 38 95 54 74 57 82 67 85 74 77 82 70 84','15 70 22 79 27 72 33 82 35 86 40 91 46 89']:
        g.tube(path,'#264E78','#5287B3',6.8,.9)
        g.line(path,'#82B1CA',1.2)

def protein(g):
    # Stylised ribbon motif, not an atomic structure.
    g.tube('8 63 18 56 12 26 25 22 40 18 39 16 49 20 67 31 73 9 83 23 99 48 57 59 75 75 86 86 84 64 93 58','#22587F','#76AFC5',4.7,.83)
    for x,y in [(21,31),(39,23),(57,30)]:
        g.poly([(x+3,y),(x+11,y-2),(x+18,y+27),(x+23,y+25),(x+18,y+44),(x+5,y+30),(x+10,y+29)],'#42A398','#1E716E',1.3)
        g.seg([(x+6,y+3),(x+13,y+28)],'#9CDBCC',1.6)
    g.tube('14 39 26 38 30 68 39 73 49 78 58 53 67 57 85 61 78 94 55 86 37 80 36 94 29 79 22 66 29 59 16 55','#925839','#EB9C4E',4.5,.8)
    for j in range(5):
        x=16+13*j;y=64-5*j
        g.path([(x,y),(x+2,y+16),(x+21,y+1),(x+17,y-12),(x+14,y-6),(x+6,y),(x,y)],'#984233','#7D403A',1.2)
    for j in range(5):
        x=16+13*j;y=64-5*j
        t=[(x,y+6),(x-12,y-12),(x-6,y-27),(x+8,y-24),(x+17,y-22),(x+19,y-15),(x+17,y-9),(x+15,y-17),(x+4,y-17),(x+4,y-11),(x+2,y-5),(x+5,y+3),(x+7,y+6)]
        g.path(t,'#D95F4A','#953E35',1.2)
        g.line([(x-2,y+1),(x-8,y-13),(x-4,y-24),(x+7,y-22)],'#FAB097',2.1)

def dna(g):
    # Looking diagonally along two stylised strands.
    def p(t,k):
        f=14.8*np.cos(t*np.pi/26)*k
        return (14+.72*t+.69*f,85-.72*t+.69*f)
    for t in np.arange(1,100,4):
        if abs(np.cos(t*np.pi/26))<.16:continue
        g.seg([p(t,1),p(t,0)],'#D0884D',3.1)
        g.seg([p(t,-1),p(t,0)],'#E6B968',3.1)
    for j,(a,b) in enumerate([(0,0),(0,26),(26,52),(52,78),(78,100)]):
        if a==b:continue
        for k in [1,-1]:
            blue=(k==1)
            t=np.linspace(a,b,90)
            pts=np.array([p(u,k) for u in t])
            edge,face,hi=('#225782','#4A88BB','#9DC6DE')if blue else ('#0C6B6C','#31A297','#88DACA')
            g.seg(pts,edge,6.2);g.seg(pts,face,4.2);g.seg(pts-[.85,.85],hi,1.2)

def nucleus(g):
    g.dot(50,50,44,'#CADEEB','#215477',1.55)
    g.dot(50,50,39,'#9FBEDE','#487BA5',1.1)
    g.oval(47,46,35.5,34,'#C5D5EA')
    for j in range(15):
        a=24*j+3;x,y=polar(50,50,41.5,a)
        g.oval(x,y,4.2,2.5,'#557FA1','#24516A',.8,rot=a)
        g.oval(x,y,2.7,1,'#E5F4ED',rot=a)
    for t in ['23 35 41 18 33 47 25 52 18 59 31 66 41 51 50 37 32 39 41 26 49 16 60 22 58 35','35 70 36 61 47 78 58 75 68 72 55 66 65 55 78 46 84 55 76 61','48 60 60 50 41 43 58 41 69 39 72 28 63 24','25 41 11 45 15 68 35 77']:
        g.tube(t,'#52618F','#7188B5',4.3,.85)
    g.dot(57,50,14,'#735985','#594271',1.45)
    g.dot(55,48,10.3,'#937CAD')
    for j in range(7):g.dot(*polar(56,49,7,j*360/7),1.8,'#BAA4CB')
    for j in [21,83,142,202,287,331]:
        for k in [-2,2]:
            g.dot(*polar(50,50,29+k,j+k*2),1.7,'#557DA4')

def biopsy(g):
    # A cut section represented as tubular profiles and a glomerulus.
    g.path('11 34 18 20 32 9 48 13 62 17 71 10 84 24 99 40 91 57 89 71 84 88 67 90 55 86 38 82 22 94 11 74 5 63 6 51 11 34','#F4DCD7','#AD645F',1.5)
    for x,y,a,b,angle in [(25,32,12,8,-44),(43,24,9,7,15),(63,23,8,6,0),(80,34,9,6,49),(81,54,10,7,-74),(74,73,12,8,-26),(54,77,8,6,12),(36,70,12,8,44),(23,52,10,7,2),(18,68,10,6,66)]:
        g.oval(x,y,a,b,'#CBDCD4','#517F7E',1.1,rot=angle)
        g.oval(x,y,a*.5,b*.44,'#FFFAEF','#5D938D',.8,rot=angle)
        for t in range(0,360,45):
            xx,yy=polar(0,0,.74,t);an=math.radians(angle)
            g.dot(x+xx*a*math.cos(an)-yy*b*math.sin(an),y+xx*a*math.sin(an)+yy*b*math.cos(an),1.15,'#425879')
    g.dot(52,49,18,'#FAEADE','#A75B5E',1.4)
    g.dot(52,49,14.3,'#F6C2AC','#C78582',1.1)
    for t in ['42 50 40 39 63 39 57 50 52 59 42 56 45 45 47 34 65 42 62 49','42 45 51 45 58 55 50 59 43 62 45 50 54 49 62 48 63 60 56 57']:
        g.tube(t,'#A34957','#E0867D',4.2,.75)
    for j in range(9):g.dot(*polar(52,49,12,j*40),1.5,'#6E4866')
    for j in [(45,47),(55,41),(53,56),(58,49),(49,51)]:g.dot(*j,1.55,'#734366')

def plasma(g):
    for x,y,s in [(35,11,.92),(64,22,.83)]:
        def tr(a):
            return np.array([x,y])+s*np.array(a)
        def A(q):
            return [tr(z) for z in q]
        g.path(A([(-14,10),(-14,30),(-14,52),(-14,72),(-14,92),(14,92),(14,72),(14,52),(14,30),(14,10)]),'#E2F1F4','#46718C',1.45)
        g.path(A([(-11,33),(-11,48),(-11,56),(-11,71),(-11,88),(11,88),(11,71),(11,56),(11,48),(11,33)]),'#F2C463' if x==35 else '#EEC372')
        g.oval(*tr((0,33)),11*s,2.65*s,'#FFE7AC','#C9974B',.85)
        if x==35:
            g.path(A([(-11,59),(-11,64),(-11,67),(-11,71),(-11,88),(11,88),(11,71),(11,67),(11,64),(11,59)]),'#9D4245')
            g.oval(*tr((0,59)),11*s,2.65*s,'#C96054','#FFD9A7',1.8)
        g.seg(A([(-7.5,20),(-7.5,72)]),'#FFF8E7',2.25)
        for t in range(26,70,6):g.seg(A([(10,t),(5 if t%12==2 else 7,t)]),'#587782',1.25)
        k='#684875' if x==35 else '#216368';c='#9577A8' if x==35 else '#419A99'
        g.poly(A([(-17,1),(-17,13),(17,13),(17,1)]),c,k,1.2)
        for i in range(-14,16,4):g.seg(A([(i,3),(i,11)]),k,1.3)
        g.oval(*tr((0,1)),17*s,3.4*s,c,k,1.3)
        g.oval(*tr((0,1)),12*s,2.1*s,k)

def heart(g):
    # Anterior view. The aortic arch passes behind the pulmonary trunk.
    g.tube('25 14 25 24 25 37 24 52','#284E72','#518AB2',12.5,1.4)
    g.tube('27 58 27 66 27 71 28 77','#284E72','#548CB4',10.5,1.3)
    for p in ['43 24 43 15 39 15 38 9','54 20 56 13 54 13 54 6','64 23 65 16 69 14 70 10']:
        g.tube(p,'#8A3D44','#CD5A50',8,1.15)
    g.tube('36 43 33 23 45 17 56 17 70 17 76 28 73 45','#8E3F45','#CE5A52',16.5,1.4)
    g.line('35 29 42 11 67 8 73 26','#E9917B',2.2)
    for y in [32,45]:
        g.tube([(67,y+6),(75,y+4),(78,y+2),(87,y)],'#8D3E41','#D56B5E',8.8,1.1)
    g.path('39 35 56 30 72 35 79 50 88 72 80 94 72 94 58 93 38 80 27 70 13 57 18 44 39 35','#BE5554','#893F43',1.5)
    g.path('21 43 43 43 67 56 72 92 56 88 37 78 27 68 22 62 17 53 21 43','#E58C74')
    g.tube('42 52 53 23 70 34 82 21','#244F71','#639BBF',13,1.3)
    g.line('51 36 63 29 72 32 82 19','#99C7D9',2.3)
    g.path('39 35 35 24 22 25 16 36 9 49 20 61 25 60 23 47 36 53 41 43 43 40 42 36 39 35','#CB6964','#903F43',1.3)
    g.path('58 39 61 31 75 33 80 44 80 51 71 48 67 46 60 44 53 46 58 39','#D87767','#903F43',1.2)
    g.line('17 41 19 32 29 28 36 34','#F0A287',2.3)
    for t in ['32 50 48 51 56 61 65 85','47 54 55 48 70 47 79 56','53 62 52 68 48 69 48 74','58 68 64 66 68 58 74 64','57 51 60 53 65 53 66 57','35 52 32 59 37 63 41 65']:
        g.tube(t,'#984342','#F7BC8F',3.3,.68)
    g.oval(25,14,5.9,1.9,'#254B69','#90B6C8',.9)

def liver(g):
    g.tube('39 14 39 27 44 46 42 62','#2F5872','#5F91B6',12.2,1.3)
    g.tube('46 50 52 57 67 64 66 81','#2B526F','#5A89AE',9.8,1.2)
    g.tube('43 48 45 54 56 66 57 79','#9F4840','#D6795D',6.2,1.1)
    g.path('15 42 33 20 68 42 92 37 89 56 71 58 57 61 44 59 35 75 16 77 12 65 12 49 15 42','#9F4443','#793F3E',1.5)
    g.path('44 55 42 60 31 61 30 72 30 78 38 83 43 75 47 69 44 62 49 58 50 67 53 76 55 81 58 83 58 81 58 79 54 71 53 62 55 55','#729A6B','#477451',1.3)
    g.path('9 51 10 27 33 13 58 20 78 24 91 22 95 28 101 41 75 52 55 50 47 58 33 59 20 70 8 82 4 71 9 51','#C25A4C','#843F3A',1.55)
    g.path('9 58 14 39 34 30 51 34 60 37 80 36 94 30 98 41 74 50 55 49 32 59 12 73 9 73 6 72 8 63 9 58','#AE4B44')
    g.line('53 20 52 32 51 44 45 55','#E6A685',3.4)
    g.line('56 21 55 33 52 43 50 51','#F5CB9B',1.3)
    g.line('17 39 22 29 34 21 44 24','#DD8A6D',3.2)
    g.line('62 24 76 29 86 25 90 29','#DE8C71',2)

def vessel(g):
    g.dot(50,50,44,'#F0B797','#A7534E',1.6)
    g.dot(50,50,40,'#D4756B','#BA5B56',1.3)
    g.dot(50,50,34,'#FED2AE','#F5A081',1.1)
    for i in range(19):
        a=i*360/19
        g.oval(*polar(50,50,37,a),1.4,4.6,'#A14D56',rot=a)
        g.oval(*polar(50,50,31,a+6),1.6,4.8,'#C67070',rot=a+6)
    g.dot(50,50,28,'#FDE7D9','#BF726B',1.3)
    for x,y,a,b,t in [(39,36,8.4,5.4,22),(57,40,8.3,5.2,-42),(41,57,9,5.4,63),(59,60,8.5,5.3,15)]:
        g.oval(x,y,a,b,'#E88470','#A63E3B',1.15,t)
        g.oval(x,y,a*.58,b*.52,'#C5594D','#F2A580',.85,t)
    g.dot(65,49,3.1,'#866E9A','#62476E',.85)

ICONS={f.__name__:f for f in [kidney,brain,tubule,lipid,protein,dna,nucleus,biopsy,plasma,heart,liver,vessel]}
def icon(ax,name,x,y,size):
    """Draw a centred anatomical or molecular detail on an inverted-y point grid."""
    ICONS[name](Art(ax,x,y,size))

def _export():
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    dest=Path(__file__).parent/'art';dest.mkdir(exist_ok=True)
    with mpl.rc_context({'svg.fonttype':'none','svg.hashsalt':'kidney_omics','pdf.fonttype':42}):
        def canvas(w,h):
            fig=plt.figure(figsize=(w/72,h/72));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,w),ylim=(h,0));ax.axis('off')
            return fig,ax
        sheet,s=canvas(600,450)
        for j,name in enumerate(ICONS):
            icon(s,name,75+j%4*150,75+j//4*150,134)
            f,a=canvas(144,144)
            icon(a,name,72,72,138)
            f.savefig(dest/(name+'.svg'),transparent=True,metadata={'Date':None})
            f.savefig(dest/(name+'.png'),transparent=True,dpi=600)
            plt.close(f)
        sheet.savefig(dest.parent/'art_preview.png',dpi=int(__import__('os').environ.get('ART_PROOF_RESOLUTION','145')),facecolor='white')
        plt.close(sheet)

if __name__=='__main__': _export()
