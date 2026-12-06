# Python API

tinymapper is a command line first: [`tinymapper`](../cli.md#tinymapper) and
[`tinymapper-report`](../cli.md#tinymapper-report). These modules are what
scripts use: a run's specification and its runner, and the report of a run,
written or read back.

```python
from tinymapper.models import JobSpec
from tinymapper.runner import TinyMapperRunner
from tinymapper.report import read_report

spec = JobSpec(mode="ChIP", sample="reads/JS001", genome="genomes/R64-1-1/R64-1-1", output="results")
TinyMapperRunner(spec).run()                       # 0 when the run went to its end
sections, tables = read_report("results/JS001.report.txt")
sections["reads"]["kept_pct"]                      # '50.74': values are text
```

## `tinymapper.models`

::: tinymapper.models
    options:
      show_root_heading: false

## `tinymapper.runner`

::: tinymapper.runner
    options:
      show_root_heading: false

## `tinymapper.report`

::: tinymapper.report
    options:
      show_root_heading: false
