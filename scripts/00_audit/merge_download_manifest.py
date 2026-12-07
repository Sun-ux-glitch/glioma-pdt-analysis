# -*- coding: utf-8 -*-
import json, os
base=r'E:\glioma_pdt_analysis\01_data'
man=json.load(open(os.path.join(base,'manifest.json'),encoding='utf-8'))
dl_path=os.path.join(base,'downloads_manifest.json')
if os.path.exists(dl_path):
    dl=json.load(open(dl_path,encoding='utf-8'))
    have={m['path'] for m in man}
    for d in dl:
        p=os.path.join(base,'downloads',d['file'])
        if p not in have:
            man.append({'label':'Stage1 下载: '+d['file'],'path':p,'exists':True,
                        'size_bytes':d['size_bytes'],'sha256':d['sha256'],'url':d['url']})
    json.dump(man,open(os.path.join(base,'manifest.json'),'w',encoding='utf-8'),ensure_ascii=False,indent=1)
print('manifest entries:',len(man))
