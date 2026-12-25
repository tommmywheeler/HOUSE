python3 - <<'P'
import glob,os
js=open('main.src.js').read().replace('//RACE//',open('race.src.js').read())
js=js.replace('SIZE_TOTAL',str(sum(os.path.getsize(f) for f in glob.glob('site/*.jpg')+glob.glob('site/*.png')+['site/house.bin'])))
open('site/main.js','w').write(js);open('site/index.html','w').write(open('index.src.html').read())
P
cp site/main.js chk.mjs; node --check chk.mjs
