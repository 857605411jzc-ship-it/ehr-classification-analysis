from enroll import *


def main():
    data=json.loads((HERE/'reconciliation.json').read_text())
    y=data['summary']
    rows=data['tables']
    assert all(x['different_rows']==0 and x['py_sha256']==x['sql_sha256'] for x in rows.values())
    print('Matched tables:',len(rows))

if __name__=='__main__':guarded(main)
