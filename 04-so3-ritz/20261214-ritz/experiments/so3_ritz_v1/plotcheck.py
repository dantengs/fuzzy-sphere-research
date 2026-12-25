"""Independent coordinate checks for the particular archived Matplotlib layout."""
from io import BytesIO
import math
import re
import zlib

from PIL import Image


def pdf_positions(data):
    pages = []
    for stream in re.findall(rb"stream\r?\n(.*?)\r?\nendstream",data,re.S):
        try:
            s = zlib.decompress(stream)
        except zlib.error:
            continue
        if b" Do" in s and b" cm /M" in s:
            pages.append(s)
    if len(pages)!=1:
        raise ValueError("unexpected vector page count")
    events = re.findall(rb"1 0 0 1 ([0-9.e+\-]+) ([0-9.e+\-]+) cm /M([0-9]+) Do",pages[0])
    result = {}
    for x,y,k in events:
        group = result.setdefault(int(k),[])
        a,b = group[-1] if group else (0.,0.)
        group.append((a+float(x),b+float(y)))
    if len(events)!=len(re.findall(rb"/M\d+ Do",pages[0])):
        raise ValueError("unknown marker transform")
    return list(result.values())


def verify_positions(files,rows,scalar=False):
    name = "scalar" if scalar else "dimensions"
    actual = pdf_positions(files[name+".pdf"])
    with Image.open(BytesIO(files[name+".png"])) as im:
        rgb = im.convert("RGB")
    width,height = rgb.size
    if (width,height)!=((2200,1000) if scalar else (2280,1080)):
        raise ValueError("image dimensions")
    expected = []
    for panel in range(2):
        if scalar:
            span = (.975-.078)/2.28
            data = [r for r in rows if panel or r[0]<=17]
            cols = [7] if panel else [5,6]
        else:
            span = (.973-.078)/2.265
            data = rows
            cols = [8,9] if panel else [5,6,7]
        largest = max([1.]+[float(r[c]) for c in cols for r in data if r[c] is not None])
        missing = set()
        for c in cols+[-1]:
            xy = []
            for row in data:
                n = row[0]
                if c==-1:
                    if n not in missing:
                        continue
                    value = None
                else:
                    value = row[c]
                    if value is None:
                        missing.add(n)
                        continue
                if scalar:
                    px = math.log(n/1.68)/math.log(1225/1.68) if panel else (n-1.35)/16.30
                    py = (.035 if c==-1 else float(value)/(1.1*largest) if panel else
                          (float(value)/largest+.125)/1.225)
                    x,y = .078+span*(1.28*panel+px),.205+.525*py
                else:
                    px = (n-1)/32
                    py = .043 if c==-1 else (float(value)/largest+.127)/1.257
                    x,y = .078+span*(1.265*panel+px),.22+.43*py
                xy.append((width*x*.36,height*y*.36))
                if not scalar:
                    color = {-1:(20,46,66), 5:(0,100,155),6:(174,70,29),7:(19,109,96),
                             8:(0,100,155),9:(19,109,96)}[c]
                    ix,iy = round(x*width),round((1-y)*height)
                    radius = {-1:7,5:5,6:10,7:13,8:5,9:13}[c]
                    # Filled and hollow markers may be concentric.
                    if not any(rgb.getpixel((i,j))==color
                               for i in range(ix-radius,ix+radius+1)
                               for j in range(iy-radius,iy+radius+1)):
                        raise ValueError("missing raster marker")
            if len(xy)>=3:
                expected.append(xy)
    # Small missing-point sets can be drawn as inline paths. Their complete
    # positions are checked in the raster. Each data series here is larger.
    actual = [group for group in actual if len(group)>=3]
    if len(actual)!=len(expected):
        raise ValueError("marker group count")
    for found,ref in zip(actual,expected):
        if len(found)!=len(ref) or any(math.dist(p,q)>1e-6 for p,q in zip(found,ref)):
            raise ValueError("vector coordinates")
    return sum(map(len,expected))
