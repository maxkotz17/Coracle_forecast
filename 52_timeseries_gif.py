import glob
import os
import pandas as pd
from PIL import Image,ImageDraw,ImageFont

#Animated GIF of Fig. 2 (09_plot_timeseries.py, timeseries_pixels_<init>_dGMT2025_coraltemp.png) across the forecast
#initializations (2026-05 onwards), with the initialization month written above each frame.
#Run locally. Output: figs/Nino_forecast/timeseries_pixels_inits.gif

files=sorted(glob.glob("figs/Nino_forecast/timeseries_pixels_2026-*_dGMT2025_coraltemp.png"))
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
frames[0].save("figs/Nino_forecast/timeseries_pixels_inits.gif",save_all=True,append_images=frames[1:],duration=[1500]*(len(frames)-1)+[3000],loop=0)
print("Saved figs/Nino_forecast/timeseries_pixels_inits.gif (" + str(len(frames)) + " frames)")
