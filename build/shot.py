import sys,time,threading,http.server,functools
from playwright.sync_api import sync_playwright as P
H=functools.partial(http.server.SimpleHTTPRequestHandler,directory='site');H.func.log_message=lambda *a:0
s=http.server.ThreadingHTTPServer(('127.0.0.1',8765),H);threading.Thread(target=s.serve_forever,daemon=True).start()
views=[a.split(':') for a in sys.argv[3:]]
with P() as p:
    b=p.chromium.launch(args=['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']);w,h=map(int,sys.argv[1].split('x'));g=b.new_page(viewport=dict(width=w,height=h),has_touch=w<500,is_mobile=w<500)
    g.on('pageerror',lambda e:print('ERR',e));g.on('console',lambda m:m.type in('error','warning') and 'ReadPixels' not in m.text and print(m.type,m.text[:300]))
    g.route('**/examples/jsm/**',lambda r:r.fulfill(path='n3/package/examples/jsm/'+r.request.url.split('/jsm/')[1],content_type='text/javascript'));g.route('**/three.module.js',lambda r:r.fulfill(path='n3/package/build/three.module.js',content_type='text/javascript'));g.route('**/fonts.g*/**',lambda r:r.abort())
    t=time.time();g.goto('http://127.0.0.1:8765/index.html',wait_until='domcontentloaded');g.wait_for_function('window.ready||document.getElementById("msg")?.textContent.includes("Couldn")',timeout=60000);g.evaluate('window.hq=1');print('ready',round(time.time()-t,1));g.wait_for_timeout(1100)
    for i,v in enumerate(views):
        g.evaluate('([m,r])=>view(m,r)',[v[0],v[1] if len(v)>1 and v[1] else None]);g.wait_for_timeout(700);g.screenshot(path=f'{sys.argv[2]}{i}.jpg',type='jpeg',quality=85,timeout=120000)
    print(g.evaluate('stat()'))
