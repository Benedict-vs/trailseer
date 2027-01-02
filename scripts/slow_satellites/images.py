"""List every science image on disk with header time, WCS corners (one row per unique image)."""
import csv, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import warnings; warnings.simplefilter("ignore")
B=Path("/export/data/bschuber"); R=["trailseer_wind2","trailseer","trailseer_check","trailseer/data/work/laptop_jfit","trailseer/data/work/satpos/repo"]
def job(f):
    from astropy.io import fits
    from astropy.wcs import WCS
    f=Path(f); h=fits.getheader(f); w=WCS(h); nx,ny=h["NAXIS1"],h["NAXIS2"]
    c=w.all_pix2world([[0,0],[nx-1,0],[nx-1,ny-1],[0,ny-1],[nx/2,ny/2]],0)
    m=sorted(f.parent.glob("*mskimg.fits"))
    return dict(sci=str(f),msk=str(m[0]) if m else "",dir=f.parent.name,night=f.name.split("_")[1][:8],open=h["SHUTOPEN"],close=h["SHUTCLSD"],filt=h.get("FILTER",""),seeing=h.get("SEEING"),gain=h.get("GAIN"),infobits=h.get("INFOBITS"),maglim=h.get("MAGLIM"),zp=h.get("MAGZP"),**{f"{a}{i}":v for i,p in enumerate(c) for a,v in zip(("ra","dec"),p)})
if __name__=="__main__":
    seen={}
    for r in R:
        for f in sorted((B/r/"data/ztf").glob("*/*sciimg.fits")): seen.setdefault(f.name,str(f))
    with ProcessPoolExecutor(20) as ex: rows=list(ex.map(job,seen.values(),chunksize=8))
    w=csv.DictWriter(open(sys.argv[1],"w",newline=""),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(len(rows),"images",len({r["night"] for r in rows}),"nights",len({r["open"] for r in rows}),"exposures; with mask",sum(bool(r["msk"]) for r in rows))
