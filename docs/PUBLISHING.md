# Publishing checklist: GitHub, GitHub Pages and Zenodo

How to put this repository on GitHub under the account
**DmytroO-codeshare**, publish the web app, and archive the code on Zenodo
under the account **DmytroOrlov** with a citable DOI. Work through the steps
in order.

Everything in the repository is already filled in: owner name, licence
(MIT), authors, ORCID iDs, affiliations and the AI declaration. Only the DOI
itself is added after step 8.

## 1. Before you start

* **Visibility.** Zenodo archives only **public** repositories. For a DOI
  now, during the revision, the repository must be public now. If you prefer
  to keep it private until acceptance, skip steps 7 to 9 until then.
* **Check the metadata once.** `CITATION.cff` (GitHub's "Cite this
  repository" button) and `.zenodo.json` (what Zenodo puts on the DOI record)
  hold the same authors, title and licence. If you change one, change the
  other: when both are present, Zenodo reads only `.zenodo.json` [1].

## 2. Create the repository

Signed in to GitHub as **DmytroO-codeshare**: **New repository**, name
`s-tys`, description from step 5, **Public**, and *no* README, licence or
.gitignore (the repository already has them).

## 3. Push the files

Unpack `s-tys-1.1.0.zip` (it contains the hidden files `.github/`,
`.gitignore`, `.zenodo.json`), then:

```bash
cd s-tys
git init
git add .
git commit -m "S-TYS 1.1.0: model, web app, tests, examples, paper scripts"
git branch -M main
git remote add origin https://github.com/DmytroO-codeshare/s-tys.git
git push -u origin main
```

Without the command line, use GitHub Desktop (File > Add local repository >
Publish repository). The web-page upload also works, but Finder hides files
whose names start with a dot: check afterwards that `.github/workflows/tests.yml`,
`.gitignore` and `.zenodo.json` are in the repository, and add any that are
missing with **Add file > Create new file**.

## 4. Check the tests

Open the **Actions** tab. The workflow "tests" runs 33 tests, the five
examples and the calibration check on Linux (Python 3.9, 3.11, 3.13),
Windows and macOS. A green tick turns the badge in the README green.

## 5. Fill the "About" box

On the repository page, click the gear next to **About**.

* **Description**:
  > Python and browser model of the system of thick yield surfaces (S-TYS):
  > stress partitioning and hetero-deformation-induced back stress in
  > heterostructured and harmonic-structure polycrystals. Code and data for
  > Beygelzimer and Orlov, Scripta Materialia.
* **Website**: `https://dmytroo-codeshare.github.io/s-tys/app/`
* **Topics**: `crystal-plasticity` `polycrystal` `micromechanics`
  `heterostructured-materials` `harmonic-structure` `back-stress`
  `yield-surface` `self-consistent` `materials-science` `python`
  `web-app`

## 6. (Optional) Protect the main branch

Settings > Branches > Add rule for `main`: require the "tests" workflow to
pass before merging.

## 7. Publish the web app with GitHub Pages

Settings > **Pages** > Build and deployment > Source: **Deploy from a
branch**; Branch: **main**, folder **/docs**; Save. After a minute or two
the app is live at

**https://dmytroo-codeshare.github.io/s-tys/app/**

(GitHub serves Pages under the account name in lower case.)

## 8. Connect Zenodo and get the DOI

Zenodo issues a DOI each time you publish a **GitHub release** of a
repository that you have switched on in Zenodo [2, 3].

**8a. Link GitHub to your Zenodo account (once).**
Log in to https://zenodo.org as **DmytroOrlov**. Open the profile menu (top
right) > **Linked accounts** > **Connect** next to GitHub [4]. GitHub asks
you to sign in: sign in as **DmytroO-codeshare** and **Authorize Zenodo**.
Zenodo can then see that account's public repositories and install a
webhook on the ones you switch on.

If you are signed in to GitHub in the same browser with another account,
sign out of GitHub first, or GitHub will offer that account instead.

**8b. Switch the repository on.**
Profile menu > **GitHub** > **Sync now** > find `DmytroO-codeshare/s-tys`
> move its slider to **On** [3]. Refresh the page to confirm.

**8c. Make the release.**
On GitHub: **Releases** > **Draft a new release** > *Choose a tag*: type
`v1.1.0` and create it on publish > *Release title*: `S-TYS 1.1.0` >
*Description*: paste the 1.1.0 entry of `CHANGELOG.md` > **Publish
release**.

**8d. Collect the DOIs.**
Within a few minutes the release appears on Zenodo, under Profile menu >
GitHub next to the repository, and in your Zenodo **Uploads**. Zenodo gives
two DOIs:

* a **version DOI**, for exactly release 1.1.0: cite this one in the paper;
* a **concept DOI**, which always resolves to the newest version.

A DOI cannot be reserved in advance for a GitHub release; it exists only
after step 8c [5]. If the editor needs a DOI before the repository can be
public, an alternative is a manual Zenodo upload of `s-tys-1.1.0.zip` with
**Reserve DOI**; later GitHub releases would then form a separate Zenodo
record, so use one route only.

**8e. Write the DOI back into the repository.**

* `README.md`: replace the line `DOI: to be added at the first release`
  with the version DOI, and paste the DOI badge offered on the Zenodo
  record (it shows Markdown for it) under the other badges.
* `CITATION.cff`: add
  ```yaml
  doi: 10.5281/zenodo.XXXXXXX            # version DOI
  identifiers:
    - type: doi
      value: 10.5281/zenodo.YYYYYYY      # concept DOI
      description: All versions
  ```
* Commit with the message "Add Zenodo DOI". Do **not** make a new release
  for this alone; it would create version 1.1.1 with a new DOI.

If the record shows wrong metadata, edit it on Zenodo (Edit > Save >
Publish); the DOI does not change.

## 9. Link the paper and the code

Suggested text for the data availability statement of the manuscript:

> The code of the model (Python and web versions), its verification tests,
> the digitised experimental data, the scripts that reproduce all results
> and figures, and the outputs of every simulation are openly available at
> https://github.com/DmytroO-codeshare/s-tys and archived at Zenodo,
> https://doi.org/10.5281/zenodo.XXXXXXX (version 1.1.0). The web app runs
> at https://dmytroo-codeshare.github.io/s-tys/app/.

When the paper is published, update `preferred-citation` in `CITATION.cff`,
the paper's entry in `.zenodo.json` (add it to `related_identifiers` with
`"relation": "isSupplementTo"`) and the citation in `README.md`, then make a
patch release `v1.1.1`. Zenodo records it as a new version under the same
concept DOI.

## References

1. Zenodo Help, *Zenodo JSON file*.
   https://help.zenodo.org/docs/github/describe-software/zenodo-json
2. Zenodo Help, *Describe software*.
   https://help.zenodo.org/docs/github/describe-software
3. Zenodo Help, *Enable a repository*.
   https://help.zenodo.org/docs/github/enable-repository
4. Zenodo Help, *Linking your GitHub/ORCID/OpenAIRE account*.
   https://help.zenodo.org/docs/profile/linking-accounts
5. A. Rümmler, *Zenodo-GitHub-Integration documentation* (2025).
   https://rue-a.github.io/github-zenodo-integration/documentation
