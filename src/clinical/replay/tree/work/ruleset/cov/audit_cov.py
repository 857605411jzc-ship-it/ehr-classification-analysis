from covariates import *
from common import run,begin
def finish():
    finish_cov()
    from summaries import audit
    audit()
def main():
    begin()
    chart_cov()
    finish()
if __name__=='__main__':run(main)
