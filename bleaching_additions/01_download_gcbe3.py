import os
import urllib.request
import pandas as pd

#Third Global Coral Bleaching Event (GCBE3, June 2014 - May 2017) bleaching and mortality observation database:
#Supplementary Data 1 of Eakin et al. (2025) Severe and widespread coral reef damage during the 2014-2017 Global Coral
#Bleaching Event, Nature Communications (doi:10.1038/s41467-025-67506-w), 15,066 surveys.
#Output: data/raw/gcbe3_supplementary_data1.xlsx and data/raw/gcbe3.csv (sheet "Bleaching & Mortality Database").
#Run locally from inside nwpacific_external/.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
URL=("https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-025-67506-w/MediaObjects/"
	"41467_2025_67506_MOESM4_ESM.xlsx")
req=urllib.request.Request(URL,headers={"User-Agent":"Mozilla/5.0"})
open("data/nwpacific/raw/gcbe3_supplementary_data1.xlsx","wb").write(urllib.request.urlopen(req,timeout=300).read())
D=pd.read_excel("data/nwpacific/raw/gcbe3_supplementary_data1.xlsx",sheet_name="Bleaching & Mortality Database")
D.to_csv("data/nwpacific/raw/gcbe3.csv",index=False)
print("Rows:",len(D))
