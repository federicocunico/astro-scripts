# astro-scripts

A growing collection of small tools for astrophotography. Each script lives in its own folder with its documentation, example data and tests.

| Script | What it does | Runs in |
|---|---|---|
| [Milky Way](milky-way/) | Turns a linear starless stack into a finished night sky: black background, colourful star clouds, dark dust lanes | Siril 1.4+ (window or command line), or plain Python |

## Using a script in Siril

1. Clone this repository or download the script you need.
2. In Siril, open **Preferences > Scripts** and add the folder that contains the `.py` file to the script paths. Copying the file into a folder that is already listed works too.
3. Restart Siril. The script appears in the **Scripts** menu.

See the README in each folder for details.

## License

[MIT](LICENSE)
