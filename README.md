# gbdraw Gallery assets

This tag holds no gbdraw source code and is not a gbdraw release. Its release
assets are the generated files of the gbdraw Gallery: Sessions, figure SVGs and
tutorial images.

In a gbdraw checkout, `gbdraw/web/gallery/artifact-manifest.json` lists each
file with its path, size, sha256 and asset name, and
`python tools/test_data.py fetch` puts the files at those paths. Asset names
start with the file's sha256, so a regenerated file is a new asset. Assets that
no branch, tag or recent commit names are removed after a few days.
