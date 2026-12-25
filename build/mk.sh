python3 - <<'P'
import glob,os
import base64,json
json.dump(base64.b64encode(open('house.bin','rb').read()).decode(),open('site/house.json','w'))
js=open('main.src.js').read().replace('//RACE//',open('race.src.js').read().replace('//SETS//',open('sets.src.js').read()).replace('//ACTS//',open('acts.src.js').read()).replace('//ROAM//',open('roam.src.js').read()+open('extra.src.js').read()))
js=js.replace('//VIEW//',open('view.src.js').read())
js=js.replace('/*PVS*/null/*END*/',open('pvs.json').read() if os.path.exists('pvs.json') else 'null')
js=js.replace('SIZE_TOTAL',str(sum(os.path.getsize(f) for f in glob.glob('site/*.jpg')+glob.glob('site/*.png')+['site/house.json'])))
open('site/main.js','w').write(js);open('site/index.html','w').write(open('index.src.html').read())
P
cp site/main.js chk.mjs; node --check chk.mjs
