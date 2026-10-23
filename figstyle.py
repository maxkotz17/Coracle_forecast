import matplotlib

#Shared figure style: Nature double-column width (183 mm), 7 pt text, 8 pt bold panel letters
WIDTH=183/25.4
LETTER=8

def apply():
	matplotlib.rcParams.update({"font.size":7,"axes.labelsize":7,"axes.titlesize":7,"xtick.labelsize":7,
		"ytick.labelsize":7,"legend.fontsize":7,"legend.title_fontsize":7})
