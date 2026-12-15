# Keep Windows from sleeping while R (Rscript) is running. The screen may still turn off.
# Exits by itself once no Rscript process has been running for 5 minutes. No power settings are changed.
Add-Type -Namespace Win32 -Name Power -MemberDefinition @'
[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint esFlags);
'@
$ES_CONTINUOUS = [uint32]2147483648; $ES_SYSTEM_REQUIRED = [uint32]1
[Win32.Power]::SetThreadExecutionState($ES_CONTINUOUS -bor $ES_SYSTEM_REQUIRED) | Out-Null
$idle = 0
while ($idle -lt 10) {
    Start-Sleep 30
    if (Get-Process Rscript -ErrorAction SilentlyContinue) { $idle = 0 } else { $idle++ }
}
[Win32.Power]::SetThreadExecutionState($ES_CONTINUOUS) | Out-Null
