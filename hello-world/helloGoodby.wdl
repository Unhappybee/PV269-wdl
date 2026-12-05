version 1.0

workflow HelloWorld {
  input {
    String name = "World"
  }

  call SayHello { input: name = name }
  call SayGoodby { input: name = name }

  # depends on both calls above, so it waits until both are finished
  call Combine {
    input:
      hello  = SayHello.outHello,
      goodby = SayGoodby.outGoodby
  }

  output {
    File greeting = SayHello.outHello
    File goodbye  = SayGoodby.outGoodby
    File combined = Combine.combinedFile
  }
}

task SayHello {
  input {
    String name
  }

  command <<<
    echo "Hello, ~{name}!"  > hello.txt
  >>>

  output {
    File outHello = "hello.txt"
  }

  runtime {
    docker: "ubuntu:22.04"
    cpu: 1
    memory: "1 GB"
    disks: "local-disk 10 HDD"
  }
}

task SayGoodby {
  input {
    String name
  }

  command <<<
    echo "Goodby, ~{name}!" > goodby.txt
  >>>

  output {
    File outGoodby = "goodby.txt"
  }

  runtime {
    docker: "ubuntu:22.04"
    cpu: 1
    memory: "1 GB"
    disks: "local-disk 10 HDD"
  }
}

task Combine {
  input {
    File hello
    File goodby
  }

  command <<<
    cat ~{hello} ~{goodby} > combined.txt
  >>>

  output {
    File combinedFile = "combined.txt"
  }

  runtime {
    docker: "ubuntu:22.04"
    cpu: 1
    memory: "1 GB"
    disks: "local-disk 10 HDD"
  }
}
