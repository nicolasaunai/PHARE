import json,sys,os
d=json.load(open(sys.argv[1])); R=lambda f:open('page/'+f).read()
t=R('tail.js').replace('TEXT\n',R('text.js')).replace('TOP,YT',sys.argv[2] if len(sys.argv)>2 else '8,[0,4]')
open('page/index.html','w').write(R('head.html')+'<style>'+R('style.css')+'</style></head><body>\n'+R('body.html')+'<script>const D='+json.dumps(d,separators=(',',':'))+'</script>\n'+t)
print(os.path.getsize('page/index.html'))
