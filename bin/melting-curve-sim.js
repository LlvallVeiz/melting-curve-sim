#!/usr/bin/env node
/**
 * Executable entry point for melting-curve-sim.
 * All logic lives in src/cli.js; this file only wires argv/stdout/stderr.
 */

import { main } from '../src/cli.js';

const { exitCode, stdout, stderr } = main(process.argv.slice(2));
if (stdout) process.stdout.write(stdout);
if (stderr) process.stderr.write(stderr);
process.exitCode = exitCode;
