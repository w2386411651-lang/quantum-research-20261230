"""十一块、最多两轮、零错误搜索的每轮最少查询槽数。完全离线。"""
import argparse
import json
from pathlib import Path

LIMIT = 10**1000
DEN = 10**2080
TABLE = Path(__file__).with_name('capacity-census.json')


def _read():
    obj = json.loads(TABLE.read_text(encoding='utf-8'))
    if (obj['blocks'], obj['rounds'], int(obj['limit'])) != (11, 2, LIMIT):
        raise ValueError('表格的参数不符')
    z = obj['epsilon_floor_2080']
    if len(z)!=2080 or not z.isascii() or not z.isdigit():
        raise ValueError('临界比例数据不完整')
    a = int(z)
    rows = obj['candidates']
    previous = 0
    exceptions = set()
    for row in rows:
        n, extra = int(row['n']), row['extra']
        if not (previous<n<=LIMIT and extra in (0,1)
                and int(row['slots'])==n+n*a//DEN+1+extra):
            raise ValueError('表格行未通过基本一致性检查')
        previous = n
        if extra:
            exceptions.add(n)
    if len(rows)!=52 or len(exceptions)!=24:
        raise ValueError('表格行数不符')
    return a, frozenset(exceptions)


_A, EXCEPTIONS = _read()


def minimum_slots(n):
    """输入每块的位置数，返回每轮最少槽数。结果为整数。"""
    if type(n) is not int or not 1<=n<=LIMIT:
        raise ValueError('每块的位置数必须是 1 到 10^1000 之间的整数')
    return n+n*_A//DEN+1+int(n in EXCEPTIONS)


def _parse(text):
    if text.startswith('10^'):
        power = text[3:]
        if 1<=len(power)<=4 and power.isascii() and power.isdigit() and int(power)<=1000:
            return 10**int(power)
    if (1<=len(text)<=1001 and text.isascii() and text.isdigit()
            and 1<=int(text)<=LIMIT):
        return int(text)
    raise argparse.ArgumentTypeError('请输入正整数，范围到 10^1000，支持 10^k 写法')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=_parse, nargs='*', help='每块位置数，可一次给出多项')
    parser.add_argument('--exceptions', action='store_true', help='列出范围内全部 24 个例外')
    parser.add_argument('--json', action='store_true', help='将大整数作为十进制字符串输出')
    args = parser.parse_args()
    if bool(args.n)==args.exceptions:
        parser.error('请给出至少一个块长，或单独使用 --exceptions')
    numbers = sorted(EXCEPTIONS) if args.exceptions else args.n
    rows = [dict(n=str(n), slots=str(minimum_slots(n)), extra=int(n in EXCEPTIONS))
            for n in numbers]
    if args.json:
        print(json.dumps(rows,indent=2))
    else:
        print('n\tslots\textra')
        for row in rows:
            print(row['n'],row['slots'],row['extra'],sep='\t')


if __name__ == '__main__':
    main()
