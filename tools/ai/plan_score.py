import json
import sys

INSTRUCTION = "Turn the player's building request into plan lines. Write only what the request says. Use only the offered words."


def build_case(row):
    offered = row["offered"]
    prompt = (
        INSTRUCTION
        + "\npurpose: " + ", ".join(offered["purposes"])
        + "\nsize: " + ", ".join(offered["sizes"])
        + "\nroof: " + ", ".join(offered["roofs"])
        + "\nwindows: " + ", ".join(offered["windows"])
        + "\ndecor: " + ", ".join(offered["decor"])
        + "\nrequest: " + row["sentence"]
    )
    return {
        "id": row["id"],
        "cat": "plan-v2",
        "player": prompt,
        "ctx": {
            "purposes": offered["purposes"],
            "sizes": offered["sizes"],
            "roofs": offered["roofs"],
            "windows": offered["windows"],
            "decor": offered["decor"],
            "eras": ["A", "B", "C"],
            "buildings": ["barn", "bench", "forge", "mill", "silo", "store", "vault"],
            "slots": ["pit", "store", "door"],
            "maxStoreys": 99,
            "sizeBudget": 99999,
        },
        "schema": "layout_hints_building",
    }


def main(argv):
    if len(argv) >= 2 and argv[1] == "cases":
        with open(argv[2], "r", encoding="utf-8") as f:
            rows = [json.loads(line) for line in f if line.strip()]
        with open(argv[3], "w", encoding="utf-8") as out:
            for row in rows:
                out.write(json.dumps(build_case(row)) + "\n")
    else:
        print("usage: plan_score.py cases <heldout.jsonl> <out.jsonl>", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main(sys.argv)
