# Simple VM Setup on Google Cloud

This guide provides a straightforward tutorial for setting up and managing a Virtual Machine (VM) on Google Cloud. It is aimed at users new to cloud computing, offering a step-by-step process to create, configure, and manage a VM instance.

## Key Concepts
- **Image:** A template for creating VM instances.
- **Snapshot:** A differential backup of an image.
- **Instance:** A running VM in Google's infrastructure.

## Setup Process

1. **Creating an Instance:** Start by selecting a region, machine configuration (CPU, memory), and boot disk. Options include public or custom images.
    - [Google Cloud Console - Compute Engine](https://console.cloud.google.com/compute)
    - [Google Cloud VM Instance Pricing](https://cloud.google.com/compute/vm-instance-pricing)

2. **Using Google Cloud SDK:** The SDK enables command-line management of your VM, including SSH access.
    - [Google Cloud SDK Installation](https://cloud.google.com/sdk/docs/quickstart)
    - [gcloud auth login](https://cloud.google.com/sdk/gcloud/reference/auth/login)

3. **Working on the VM:** After SSH-ing into the VM, you can install necessary tools and software.
    - [SSH-ing into your VM](https://cloud.google.com/compute/docs/ssh-in-browser)
    - [Sample Setup Script](https://github.com/shankara-a/sa-base/blob/master/gcp/setup_image.sh)
    - [Setting Up GitHub SSH Keys](https://help.github.com/en/github/authenticating-to-github/adding-a-new-ssh-key-to-your-github-account)

4. **Saving an Instance as an Image:** Once configured, the VM can be saved as an image for future use.
    - [Creating and Managing Images](https://cloud.google.com/compute/docs/images)

## Additional Tools

- **SSH Key Setup:** For easier access to GitHub repositories from your VM.
    - [Adding SSH Key to GitHub](https://help.github.com/en/github/authenticating-to-github/adding-a-new-ssh-key-to-your-github-account)
    - [Changing Remote URLs from HTTPS to SSH](https://help.github.com/en/github/using-git/changing-a-remotes-url#switching-remote-urls-from-https-to-ssh)

- **GCSFuse:** To mount Google Cloud Storage buckets as file systems on your VM.
    - [GCSFuse Installation Instructions](https://github.com/GoogleCloudPlatform/gcsfuse/blob/master/docs/installing.md)
    - [Google Cloud Storage FUSE](https://cloud.google.com/storage/docs/gcs-fuse)

- **Resizing Disks:** Guidelines for adjusting disk size on the fly.
    - [Resize Your Persistent Disk on Google Cloud](https://medium.com/google-cloud/resize-your-persist-disk-on-google-cloud-on-the-fly-b3491277b718)

- **Setting Up Jupyter:** Instructions for running Jupyter notebooks on your VM with SSH tunneling.
    - [Setting Up Jupyter on a VM](https://github.com/shankara-a/sa-base/blob/master/gcp/add_to_bashrc.txt)
    - [Jupyter Notebook SSH Tunneling](https://medium.com/google-cloud/jupyter-notebook-on-google-cloud-platform-ssh-87f66f6d35f4)