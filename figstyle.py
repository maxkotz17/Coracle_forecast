import matplotlib

#Shared figure style: Nature double-column width (183 mm), 7 pt text, 8 pt bold panel letters
WIDTH=183/25.4

#Figure folders: hindcast validation (pre-2026/27 El Nino) and the 2026/27 El Nino forecast
import os as _os
for _d in ["figs/hindcast_validation","figs/Nino_forecast"]:
	_os.makedirs(_d,exist_ok=True)
LETTER=8

def apply():
	matplotlib.rcParams.update({"font.size":7,"axes.labelsize":7,"axes.titlesize":7,"xtick.labelsize":7,
		"ytick.labelsize":7,"legend.fontsize":7,"legend.title_fontsize":7})
