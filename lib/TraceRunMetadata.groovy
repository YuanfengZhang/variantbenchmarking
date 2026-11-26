import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.FileAlreadyExistsException
import java.time.LocalDate
import java.time.ZoneOffset

/** Durable naming date, independent of task cache and resume launch time. */
class TraceRunMetadata {
    static Map resolve(Path root, String uuid, Path registry) {
        UUID.fromString(uuid)
        def locations = [
            registry.resolve("${uuid}.json"),
            root.resolve(uuid).resolve('run.json')
        ]
        def existing = locations.findAll { Files.exists(it) }
            .collect { new JsonSlurper().parse(it.toFile()) }
        if (existing && existing.any { it != existing[0] })
            throw new IllegalStateException("Conflicting trace run metadata for ${uuid}")
        def descriptor = existing ? existing[0] : null
        if (!descriptor && Files.isDirectory(root.resolve(uuid).resolve('native')))
            throw new IllegalStateException("Missing trace run metadata for existing native evidence: ${uuid}")
        if (!descriptor)
            descriptor = [
                uuid:       uuid,
                date:       LocalDate.now(ZoneOffset.UTC).toString().replace('-', ''),
                timezone:   'UTC',
                schema:     2,
                date_basis: 'first_trace_naming'
            ]
        if (descriptor.uuid != uuid || descriptor.schema != 2 || !(descriptor.date ==~ /\d{8}/))
            throw new IllegalStateException("Invalid trace run metadata for ${uuid}")
        LocalDate.parse(descriptor.date, java.time.format.DateTimeFormatter.BASIC_ISO_DATE)
        locations.each { target ->
            Files.createDirectories(target.parent)
            if (!Files.exists(target)) {
                def temporary = Files.createTempFile(target.parent, '.run-', '.json')
                try {
                    Files.writeString(temporary, JsonOutput.prettyPrint(JsonOutput.toJson(descriptor)) + '\n')
                    try {
                        Files.createLink(target, temporary)
                    } catch (FileAlreadyExistsException ignored) {
                    }
                } finally {
                    Files.deleteIfExists(temporary)
                }
            }
            if (new JsonSlurper().parse(target.toFile()) != descriptor)
                throw new IllegalStateException("Conflicting trace run metadata for ${uuid}")
        }
        return descriptor
    }
}
