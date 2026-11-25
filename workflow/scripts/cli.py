#!/usr/bin/env python3
"""Command line interface boilerplate.

One click group, one subcommand per analysis step. Copy a subcommand for each
new script and keep the argument names identical to the shell calls in
workflow/rules/*.smk, so the two stay readable side by side.

Run it with `python3 workflow/scripts/cli.py --help`.
"""

import logging
import sys

import click

VERSION = "0.1.0"


def setup_logging(level):
    logging.basicConfig(
        level=getattr(logging, level),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(VERSION, "--version", "-V")
@click.option(
    "--log-level",
    type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR"], case_sensitive=False),
    default="INFO",
    show_default=True,
    help="Logging verbosity.",
)
@click.pass_context
def cli(ctx, log_level):
    """McDonald-Kreitman helper commands."""
    setup_logging(log_level.upper())
    ctx.ensure_object(dict)
    ctx.obj["log_level"] = log_level


@cli.command()
@click.option(
    "--input",
    "input_path",
    type=click.Path(exists=True, dir_okay=False, readable=True),
    required=True,
    help="Input file.",
)
@click.option(
    "--out",
    type=click.Path(dir_okay=False, writable=True),
    required=True,
    help="Output file.",
)
@click.option(
    "--mode",
    type=click.Choice(["fast", "full"], case_sensitive=False),
    default="full",
    show_default=True,
    help="How much work to do.",
)
@click.option("--threads", type=click.IntRange(min=1), default=1, show_default=True)
@click.option("--force", is_flag=True, help="Overwrite an existing output.")
def example(input_path, out, mode, threads, force):
    """Example step: describe in one line what this does."""
    log = logging.getLogger("example")
    log.info("reading %s", input_path)

    # Replace with the real implementation. Keep the structure: read inputs,
    # do the work, write the output atomically so a crash cannot leave a
    # half-written file that a later run considers up to date.
    raise NotImplementedError("TODO: implement example")


def main(argv=None):
    try:
        return cli.main(args=argv, standalone_mode=False) or 0
    except NotImplementedError as exc:
        logging.getLogger("cli").error("%s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
