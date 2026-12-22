"""Одна точка входа для всей обработки готовой серии."""
from analysis_cfd import analyse
from check_results import check
from figures import draw
from notes import reports

if __name__ == "__main__":
    table, references, failures = analyse()
    draw(table, references)
    reports(table, failures)
    check()
