from pathlib import Path
import csv
out=Path('outputs/host06')
d=list(csv.DictReader(open(out/'regions.csv')))
def txt(x,y,t,size=15,c='#455469',a='start',w=400):
 return f'<text x="{x}" y="{y}" text-anchor="{a}" font-size="{size}" font-weight="{w}" fill="{c}">{t}</text>'
def x(y):return 82+37*(y-2003)
def y(v):return 450-.72*v
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 565" width="1080" height="565" font-family="PingFang SC,Microsoft YaHei,sans-serif"><rect width="1080" height="565" fill="#fcfbf7"/>',txt(45,50,'2003–2024 年，冲绳的川崎病报告率每年均低于近畿六府县均值',27,'#15283b',w=700),txt(45,83,'日本全国调查  ·  每 10 万名 0–4 岁儿童  ·  地区内各府县等权'),'<rect x="693" y="125" width="111" height="325" fill="#ebe8df"/>',txt(748,117,'2020–22',14,a='middle')]
for v in range(0,451,100):
 s.extend([f'<path d="M80 {y(v)}H863" stroke="#d0d5d8"/>',txt(67,y(v)+5,str(v),14,a='end')])
for yr in [2003,2006,2009,2012,2015,2018,2021,2024]:s.append(txt(x(yr),476,str(yr),14,a='middle'))
for key,name,color,dy in [('Kinki6','近畿六府县','#164668',-5),('mainland','其余地区均值¹','#888879',12),('Okinawa','冲绳','#c24a24',0)]:
 pts=' '.join(f"{x(int(r['year']))},{y(float(r[key])):.2f}" for r in d)
 s.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="3.5" stroke-linejoin="round"/>')
 s.append(txt(875,y(float(d[-1][key]))+dy,name,17,color,w=600))
s.append(txt(45,516,'¹ 灰线为除北海道和冲绳外的 45 个都府县均值，包含近畿。近畿六府县为滋贺、京都、大阪、兵库、奈良、和歌山。',14))
s.append(txt(45,541,'地区数据不能代表个体祖源、民族身份或基因效应。来源为 JNSKD 第 19–28 回及项目 long.csv。',14))
(out/'regions.svg').write_text(''.join(s)+'</svg>')
