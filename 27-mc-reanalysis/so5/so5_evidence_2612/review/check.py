import sys
from pathlib import Path
sys.path.insert(0,'../literature_review_2612_27410/python_deps')
import pymupdf as fitz
from PIL import Image
D=fitz.open('report.pdf')
print('pages toc',len(D),len(D.get_toc()))
urls=set()
for i,P in enumerate(D):
    blocks=P.get_text('blocks')
    last=max((x[3] for x in blocks if x[1]<785),default=0)
    print(i+1,round(last),end=' | ')
    urls.update(u['uri'] for u in P.get_links() if 'uri' in u)
    img=P.get_pixmap(matrix=fitz.Matrix(1.65,1.65),alpha=False)
    img.save('review/p%d.png'%(i+1))
print('\n',*sorted(urls),sep='\n')
for j,group in enumerate([range(1,7),range(7,13),range(13,19),range(19,len(D)+1)]):
    pic=Image.new('RGB',(3*411,((len(group)+2)//3)*578),'#abbcc3')
    for a,n in enumerate(group):
        q=Image.open('review/p%d.png'%n)
        q.thumbnail((401,568),Image.Resampling.LANCZOS)
        pic.paste(q,(5+a%3*411,5+a//3*578))
    pic.save('review/s%d.png'%j)
