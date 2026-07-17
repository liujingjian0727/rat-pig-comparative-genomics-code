# GitHub and Zenodo publishing workflow

## Submission release

1. Create an empty public GitHub repository named `rat-pig-comparative-genomics-code`.
2. Upload or push this directory to the `main` branch.
3. Check and replace any remaining metadata that you want to add, such as an ORCID.
4. Connect GitHub in Zenodo and enable this repository.
5. On GitHub, create the tag and release `v1.0.0-submission`.
6. Zenodo will archive the release and assign a DOI after the record is published.
7. Add the resulting DOI badge and DOI field to README/CITATION.cff on `main`. The archived submission release remains unchanged.

Suggested commands after creating the empty GitHub repository:

```bash
git init
git add .
git commit -m "Prepare manuscript-submission code release"
git branch -M main
git remote add origin https://github.com/USERNAME/rat-pig-comparative-genomics-code.git
git push -u origin main

git tag -a v1.0.0-submission -m "Manuscript-submission release"
git push origin v1.0.0-submission
```

Create the GitHub Release from the pushed tag after the repository has been enabled in Zenodo.

## Accepted-manuscript update

Do not modify or replace the archived submission release. Commit the peer-review changes to `main`, update `CHANGELOG.md`, set the software version to `1.1.0`, and create:

```bash
git tag -a v1.1.0-accepted -m "Accepted-manuscript release"
git push origin main v1.1.0-accepted
```

Zenodo will archive the new GitHub release as a new software version. The old version-specific DOI remains valid, while Zenodo also maintains a concept DOI linking all versions.
