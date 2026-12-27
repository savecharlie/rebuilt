"""page.template.html + clips/ -> earshot.html, one file with the sounds inside it"""
import base64, json
m = json.load(open('clips/meta.json'))
for k in m: m[k]['wav'] = base64.b64encode(open(f'clips/{k}.wav', 'rb').read()).decode()
t = open('page.template.html').read(); assert t.count('/*CLIPS*/null') == 1
open('earshot.html', 'w').write(t.replace('/*CLIPS*/null', json.dumps(m)))
