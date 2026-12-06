import yaml

with open(snakemake.output[0], "w") as f:
    yaml.safe_dump({"result": 6}, f)
