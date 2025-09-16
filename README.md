# Installation and Setup

This repository requires **MATLAB** and the **Field II Ultrasound Simulation Software**. Follow the instructions below to set up your environment.

---

## 1. Install Field II

Download and install Field II separately:

- Visit the [Field II download page](http://field-ii.dk/).
- Follow the installation instructions provided there.
- **Mac users:** The installation may require running an additional terminal command (see the Field II page for details).

---

## 2. Configure MATLAB Startup Paths

To ensure MATLAB always loads the necessary repositories, configure your `startup.m` script:

1. **Check your MATLAB userpath**

   ```matlab
   userpath

Note the directory that is returned (this is your MATLAB userpath).

2. **Create or update your `startup.m` file**

   * Copy `startup_temp.m` from this repository into your userpath directory.
   * Rename it to `startup.m`.
   * If you already have a custom `startup.m`, add the new code instead of overwriting it.

3. **Add repository paths**

   * Edit `startup.m` and set the `paths` variable to include the **absolute paths** to:

     * The `artery_OED` repository
     * The `Field II` repository

4. **Verify your setup**

   ```matlab
   which startup
   ```

   The output should point to your `startup.m` file.

   Restart MATLAB. The `artery_OED` repository should now be in your MATLAB path automatically.

**Note:** MATLAB automatically runs `startup.m` from your userpath on launch if:

1. The file is named exactly `startup.m`.
2. It is located in the MATLAB userpath directory.

---

## 3. (Optional) Configure `getDataFolder.m`

The helper function `getDataFolder.m` can be used to manage dataset locations across machines.

To use it:

* Place `getDataFolder.m` in a directory on your MATLAB path (for example, your userpath).
* Customize it to return the correct data directories for your setup.

---

✅ With these steps, your environment should be ready to run the repository’s problem files.