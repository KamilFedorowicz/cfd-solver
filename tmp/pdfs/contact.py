from PIL import Image,ImageOps
from pathlib import Path
files=sorted(Path("tmp/pdfs").glob("review-*.png"))
sheet=Image.new("RGB",(1202,4*850),"#bbbbbb")
for i,f in enumerate(files):
    im=Image.open(f)
    sheet.paste(im,((i%2)*601,(i//2)*850))
sheet.save("tmp/pdfs/contact.png")
