"""Small FIGURE readout. No original laser counts are present here.

With no arguments use the supplied table of derived upper trace pixels.
Optionally pass the path to a matching RGB rendering of the published PDF
page 7. Rasterizer and compression can affect pixel selections.
"""
import csv
from pathlib import Path
import sys
from isotopes import DATA, positions

# Pixel origins at top left, zero based, half-open windows.
# Left: two transitions with common upper Fmax-1. Upper limits on y for
# 143,145 avoid the isotope label. Right: four isolated diagonal features.
windows = {
    (147, 452): [(265,299,143,220),(381,395,143,220)],
    (146, 452): [(318,341,227,304),(398,405,227,304)],
    (145, 452): [(200,230,349,388),(396,406,310,388)],
    (144, 452): [(318,344,394,471),(403,415,394,471)],
    (143, 452): [(190,219,516,554),(406,416,477,554)],
    (145, 468): [(u,v,310,388) for u,v in [(797,827),(846,885),(905,933),(940,969)]],
    (143, 468): [(u,v,477,554) for u,v in [(771,801),(834,867),(892,920),(924,955)]],
}

def extract(filename):
    from PIL import Image
    image = Image.open(filename).convert('RGB')
    assert image.size == (1191,1582)
    for (mass, wavelength), groups in windows.items():
        for i,(l,r,top,bottom) in enumerate(groups):
            for x in range(l,r):
                record = [mass,wavelength,i,x]
                for threshold in (80,110,140):
                    record.append(next((y for y in range(top,bottom)
                                        if max(image.getpixel((x,y))) < threshold),bottom))
                yield record

def features(rows, k=5):
    out={}
    for (m,w), groups in windows.items():
        coords=[]
        for i in range(len(groups)):
            points = [(row[k],row[3]) for row in rows if row[:3]==[m,w,i]]
            top = min(points)[0]
            xs = [x for y,x in points if y==top]
            coords.append(sum(xs)/len(xs))
        out[m,w]=coords
    return out

def compare(rows,k):
    print('RGB cutoff', (80,110,140)[k-4])
    peaks=features(rows,k)
    for row in DATA:
        mass,i2,b,x,y=row
        fmax=(i2+5)/2
        a,c=peaks[mass,452]
        v={(f,g):z for f,g,z in positions(row,0)}
        gap=v[fmax-1,fmax-1]-v[fmax,fmax-1]
        print('452', mass, a,c,'gap in MHz, plot and model', round(1000*(c-a)/30.225,2),round(float(gap),2))
        if (mass,468) not in peaks:
            continue
        coords=peaks[mass,468]
        dx=coords[-1]-coords[0]
        print('468',mass, coords,'plot',1000*dx/31.77,
              'sensitivity',1000*(dx-4)/31.87,1000*(dx+4)/31.67)
        for ratio in [None,1.455]:
            diag={f:z for f,g,z in positions(row,1,ratio) if f==g}
            print('ratio',ratio,'span',float(diag[2]-diag[5]),
                  'positions (MHz)',[round(float(diag[f]),2) for f in (5,4,3,2)])

if __name__=='__main__':
    if len(sys.argv)>1:
        rows=list(extract(sys.argv[1]))
    else:
        with Path(__file__).with_name('figure5.csv').open() as file:
            table=csv.reader(file)
            next(table)
            rows=[list(map(int,r)) for r in table]
    for k in (5,4,6):
        compare(rows,k)
