---
tags: [skill-creator]
max_turns: 20
timeout_seconds: 600
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

my nextflow process runs yallhap classify ${vcf} -t ${params.tree} -s ${params.snp_db} -o ${id}.json and a handful of samples fail with exit status 1, but the json file is there for them. what is going on and how should I change the process?
