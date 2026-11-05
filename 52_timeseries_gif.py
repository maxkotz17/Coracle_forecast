import glob
import sys
import os
import pandas as pd
from PIL import Image,ImageDraw,ImageFont

#Animated GIF of Fig. 2 (09_plot_timeseries.py, timeseries_pixels_<init>_dGMT2025_coraltemp.png) across the forecast
#initializations (2026-05 onwards), with the initialization month written above each frame.
#Run locally. Output: figs/Nino_forecast/timeseries_pixels_inits.gif; with a spec argument (v2_mixed / v2_linear) the
#frames and the GIFs are in figs/Nino_forecast/<spec>/ (09 <tag> pixels <spec>), one per product: _k and _p50

D="figs/Nino_forecast/" + (sys.argv[1] + "/" if len(sys.argv)>1 else "")

#v2 specs: one GIF per forecast product (09 frames _k / _p50; user 2026-10-30)
for SX in (["_k","_p50","_kn"] if len(sys.argv)>1 else [""]):
	files=sorted(glob.glob(D + "timeseries_pixels_2026-*_dGMT2025_coraltemp" + SX + ".png"))
	font=ImageFont.truetype("DejaVuSans-Bold.ttf",36)
	frames=[]
	for f in files:
		im=Image.open(f).convert("RGB")
		im=im.resize((im.width//2,im.height//2),Image.LANCZOS)
		fr=Image.new("RGB",(im.width,im.height+60),"white")
		fr.paste(im,(0,60))
		init=pd.Period(os.path.basename(f).split("_")[2],"M").strftime("%B %Y")
		ImageDraw.Draw(fr).text((fr.width//2,30),"Initialization: " + init,fill="black",font=font,anchor="mm")
		frames.append(fr.quantize(colors=255,method=Image.MEDIANCUT))
	frames[0].save(D + "timeseries_pixels_inits" + SX + ".gif",save_all=True,append_images=frames[1:],duration=1000,loop=0)
	print("Saved " + D + "timeseries_pixels_inits" + SX + ".gif (" + str(len(frames)) + " frames)")
