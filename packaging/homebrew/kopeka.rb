class Kopeka < Formula
  desc "Fast multithreaded long-read haploid bacterial genome assembler"
  homepage "https://github.com/tseemann/kopeka"
  url "https://github.com/tseemann/kopeka/archive/refs/tags/v0.1.0.tar.gz"
  sha256 "REPLACE_WITH_RELEASE_TARBALL_SHA256"
  license "GPL-3.0-only"

  depends_on "zlib-ng"

  def install
    system "make", "-j#{ENV.make_jobs}", "PREFIX=#{prefix}"
    system "make", "install", "PREFIX=#{prefix}"
  end

  test do
    assert_match "kopeka", shell_output("#{bin}/kopeka -V")
    assert_match "--fast", shell_output("#{bin}/kopeka -h 2>&1")
  end
end
