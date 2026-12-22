Bro CFD for www.brocompiler.com/cfd/

1. Put the "cfd" folder in the root of your brocompiler repository, next to "notebook".
2. sitemap.xml and robots.txt go in the root of the repository.
   If you already have them, add only the /cfd/ entry to your sitemap.xml
   and the Sitemap line to your robots.txt.
3. Google Analytics: open cfd/analytics.js and replace G-XXXXXXXXXX
   with your Measurement ID (Google Analytics > Admin > Data streams > your web stream).
   Until you do, nothing is tracked.
4. Commit and push. After GitHub Pages updates, open www.brocompiler.com/cfd/ to check it.
5. Google Search Console: open the brocompiler.com property > Sitemaps,
   type sitemap.xml and press Submit. Then use URL inspection on
   https://www.brocompiler.com/cfd/ and press Request indexing.

Events you will see in Google Analytics (Reports > Engagement > Events):
  cfd_step      which step was opened (geometry, mesh, ... code), and 2D or 3D
  cfd_mode      switching between 2D and 3D
  cfd_example   which ready-made case was opened
  cfd_run       solver runs
  cfd_upload    uploaded geometry, by file type
  cfd_download  zip, Python, picture, CSV, VTK or case file
