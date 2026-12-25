# Contributing to AF-Analysis

We appreciate your interest in contributing to AF-Analysis! This guide details how to contribute to the AF-Analysis project in a way that is efficient for everyone.

## Table of Contents

- [Code of Conduct](#code-of-conduct)
- [Getting Started](#getting-started)
- [How Can I Contribute?](#how-can-i-contribute)
- [Style Guide](#style-guide)
- [Pull Requests](#pull-requests)
- [Issue Tracking](#issue-tracking)

## Code of Conduct

All contributors are expected to adhere to the project's [Code of Conduct](code_of_conduct.md). Please read the document before contributing. 

## Getting Started

1. Fork the project repository and clone your fork:
   
    ```
    git clone git@github.com:samuelmurail/af_analysis
    ```

2. Create a new branch for your changes:
   
    ```
    git checkout -b name-of-your-branch
    ```

3. Make your changes and commit them:
   
    ```
    git commit -m "Detailed commit message"
    ```

4. Push your changes to your fork:
   
    ```
    git push origin name-of-your-branch
    ```

5. Create a pull request from your branch to the AF-Analysis main branch.

## How Can I Contribute?

There are many ways you can contribute, beyond writing code. If you can write, draw, design, or organize, we would love your help. Here are some ways to contribute:

- Improve documentation
- Fix bugs or add new features
- Design UI or graphics
- Write tutorials or blog posts
- Review code submissions
- Test the application and report issues

## Style Guide

We use the [Black](https://black.readthedocs.io/en/stable/) code formatter for this project. Please ensure your contributions adhere to this standard before submitting a pull request. You can check and format your code using Black:

 ```
 black your_file.py
 ```

Black will automatically format your code to meet the style guide.

## Pull Requests

Pull requests are the best way to propose changes to the codebase. We actively welcome your pull requests:

1. Fork the repo and create your branch from `main`.
2. If you've added code that should be tested, add tests.
3. If you've changed APIs, update the documentation.
4. Ensure the test suite passes.
5. Make sure your code lints and is formatted with Black.
6. Issue that pull request!

### Scores taken from a published method

A score that reimplements a published method is checked against that method's
own code, and not only against values written down once. `benchmark/`
downloads each original at a pinned commit, runs it on every model of
`tests/inputs` and writes `tests/reference_scores.json`, which
`tests/test_reference_scores.py` compares the dataframe with. The JSON is
committed, so running the test suite needs neither the network nor the
originals. When you add such a score, add its original to `benchmark/` the
same way; see `benchmark/README.md`.

## Issue Tracking

We use GitHub issues to track public bugs and requests. Please ensure your description is clear and has sufficient instructions to be able to reproduce the issue.

## Any questions?

Don't hesitate to contact us if you have any questions. Contact [@samuelmurail](mailto:samuel.murail@u-paris.fr) or ask your question on issues.

Thank you for your contributions!
