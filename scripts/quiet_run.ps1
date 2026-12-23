# quiet_run.ps1 <program> [arguments]: runs a program so that Windows opens no error box for it or for anything it starts.
# @author Olumuyiwa Oluwasanmi
#
# Windows opens a box when a program cannot start (0xc0000142, for example when a test run is stopped while it starts
# programs) or crashes. The error mode is inherited, so one call here covers a whole build or test run. The error itself
# is not hidden: the program still ends with its code.
$kernel = Add-Type -PassThru -Name ErrorMode -Namespace NimbleCAS -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetErrorMode(uint mode);'
$null = $kernel::SetErrorMode(0x8003)  # no box for a critical error, a crash or a missing file
$program, $rest = $args  # no param block: it would take -P for one of its own names
& $program @rest
exit $LASTEXITCODE
