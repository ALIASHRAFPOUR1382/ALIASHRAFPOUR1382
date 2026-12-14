"""Generate a profile panel from public GitHub data; no personal token required."""
import json
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.request import Request, urlopen
from html import escape

USER = 'ALIASHRAFPOUR1382'
DEST = Path(__file__).resolve().parents[1] / 'assets' / 'activity.svg'


def fetch(path):
    req = Request('https://api.github.com/' + path, headers={
        'Accept': 'application/vnd.github+json', 'User-Agent': 'research-profile-dashboard',
    })
    with urlopen(req, timeout=30) as response:
        return json.load(response)


def render(account, events, today):
    days = [today - timedelta(days=29-i) for i in range(30)]
    counts = Counter()
    seen = set()
    for event in events:
        if event['id'] in seen:
            continue
        seen.add(event['id'])
        if event['repo']['name'].lower() == f'{USER}/{USER}'.lower():
            continue
        day = datetime.fromisoformat(event['created_at'].replace('Z', '+00:00')).date()
        if day in days:
            counts[day] += 1
    def text(x,y,s,size=16,color='#c1d0e8',weight=400):
        return f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(s))}</text>'
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="320" viewBox="0 0 1200 320" role="img" aria-label="Public GitHub account activity"><rect x="1" y="1" width="1198" height="318" rx="16" fill="#101e30" stroke="#344963"/>', text(32,42,'PUBLIC GITHUB ACTIVITY',17,'#70e7d5',700)]
    for i,(label,value) in enumerate([('PUBLIC REPOSITORIES',account['public_repos']),('FOLLOWERS',account['followers']),('RECENT PUBLIC EVENTS',sum(counts.values()))]):
        x=32+i*390
        items += [text(x,83,label,13),text(x,119,value,32,'#f2f7ff',700)]
    peak=max([1,*counts.values()])
    for i,day in enumerate(days):
        h=80*counts[day]/peak
        x=32+i*38
        items.append(f'<rect x="{x}" y="{224-max(2,h):.2f}" width="25" height="{max(2,h):.2f}" rx="3" fill="{"#65e7d1" if h else "#344963"}"/>')
    items += [text(32,249,days[0].isoformat(),12),text(1062,249,days[-1].isoformat(),12),text(32,281,'Public events returned by GitHub API · last 30 UTC days · profile repository excluded',15),text(32,302,'Not total commits or contributions; API results may be incomplete or delayed.',13),'</svg>']
    return ''.join(items)


def main():
    account=fetch(f'users/{USER}')
    events=[]
    for page in range(1,11):
        batch=fetch(f'users/{USER}/events/public?per_page=100&page={page}')
        events.extend(batch)
        if len(batch)<100:
            break
    DEST.write_text(render(account,events,datetime.now(timezone.utc).date()),encoding='utf-8')


if __name__=='__main__':
    main()
